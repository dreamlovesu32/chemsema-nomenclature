//! P-27 C60-Ih and C70-D5h(6) fullerene parents as real cage graphs.

use std::collections::{HashMap, HashSet};

use crate::english::advanced::{FullereneParent, attached_fusion_prefix};
use crate::english::alkane::{ALKANE_STEM_LIMIT, alkane_root};
use crate::english::cross_chapter::isomorphism_assignments;
use crate::english::fundamentals::{
    Element, basic_numerical_term, complex_numerical_term, parse_basic_numerical_term,
    parse_complex_numerical_term, standard_bonding_number,
};
use crate::english::hantzsch_widman::{
    HwSaturation, name_hantzsch_widman_graph, parse_hantzsch_widman_name,
};
use crate::english::p25_bridges::{
    P25BridgeAttachment, P25BridgeFragment, P25BridgeFragmentAtom, P25BridgeFragmentBond,
    p25_homogeneous_bridge_fragment, preferred_p25_bridge_prefix,
};
use crate::english::p25_fused_parents::{p25_component_graph, p25_component_names};
use crate::english::parent_graph::{atomic_number, element_from_atomic_number};
use crate::english::parent_hydrides::a_prefix;
use crate::english::polycycles::heteroatom_seniority;
use crate::english::preferred::{P5226FullereneBase, p52_2_6_modified_fullerene_name_is_pin};
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::parser::parse_hydrocarbon_name;

#[derive(Debug)]
pub(crate) struct P27FullereneParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Debug, Clone, Copy)]
enum FullerenePinBase {
    C60,
    C70,
}

impl FullerenePinBase {
    fn atom_count(self) -> usize {
        match self {
            Self::C60 => 60,
            Self::C70 => 70,
        }
    }

    fn bonds(self) -> &'static [(usize, usize, u8)] {
        match self {
            Self::C60 => C60_BONDS,
            Self::C70 => C70_BONDS,
        }
    }

    fn preferred_base(self) -> P5226FullereneBase {
        match self {
            Self::C60 => P5226FullereneBase::C60Ih56,
            Self::C70 => P5226FullereneBase::C70D5h6_56,
        }
    }
}

const C60_BONDS: &[(usize, usize, u8)] = &[
    // P-27.3, Fig. 2.29: IUPAC systematic C60 locants. Bond orders are
    // transferred from an isomorphic Kekule form; atom ids now denote the
    // printed fullerene locants and can safely support P-27.4-P-27.6.
    (1, 2, 1),
    (1, 5, 1),
    (1, 9, 2),
    (2, 3, 1),
    (2, 12, 2),
    (3, 4, 1),
    (3, 15, 2),
    (4, 5, 2),
    (4, 18, 1),
    (5, 6, 1),
    (6, 7, 2),
    (6, 20, 1),
    (7, 8, 1),
    (7, 22, 1),
    (8, 9, 1),
    (8, 25, 2),
    (9, 10, 1),
    (10, 11, 2),
    (10, 26, 1),
    (11, 12, 1),
    (11, 29, 1),
    (12, 13, 1),
    (13, 14, 2),
    (13, 30, 1),
    (14, 15, 1),
    (14, 33, 1),
    (15, 16, 1),
    (16, 17, 1),
    (16, 34, 2),
    (17, 18, 2),
    (17, 37, 1),
    (18, 19, 1),
    (19, 20, 2),
    (19, 38, 1),
    (20, 21, 1),
    (21, 22, 2),
    (21, 40, 1),
    (22, 23, 1),
    (23, 24, 1),
    (23, 42, 2),
    (24, 25, 1),
    (24, 44, 2),
    (25, 26, 1),
    (26, 27, 2),
    (27, 28, 1),
    (27, 45, 1),
    (28, 29, 1),
    (28, 47, 2),
    (29, 30, 2),
    (30, 31, 1),
    (31, 32, 1),
    (31, 48, 2),
    (32, 33, 2),
    (32, 50, 1),
    (33, 34, 1),
    (34, 35, 1),
    (35, 36, 1),
    (35, 51, 2),
    (36, 37, 1),
    (36, 53, 2),
    (37, 38, 2),
    (38, 39, 1),
    (39, 40, 1),
    (39, 54, 2),
    (40, 41, 2),
    (41, 42, 1),
    (41, 55, 1),
    (42, 43, 1),
    (43, 44, 1),
    (43, 57, 2),
    (44, 45, 1),
    (45, 46, 2),
    (46, 47, 1),
    (46, 58, 1),
    (47, 48, 1),
    (48, 49, 1),
    (49, 50, 2),
    (49, 59, 1),
    (50, 51, 1),
    (51, 52, 1),
    (52, 53, 1),
    (52, 60, 2),
    (53, 54, 1),
    (54, 55, 1),
    (55, 56, 2),
    (56, 57, 1),
    (56, 60, 1),
    (57, 58, 1),
    (58, 59, 2),
    (59, 60, 1),
];

const C70_BONDS: &[(usize, usize, u8)] = &[
    // P-27.3, Fig. 2.29: IUPAC systematic C70 locants. Bond orders are
    // transferred from an isomorphic Kekule form.
    (1, 2, 1),
    (1, 6, 2),
    (1, 9, 1),
    (2, 3, 2),
    (2, 12, 1),
    (3, 4, 1),
    (3, 15, 1),
    (4, 5, 1),
    (4, 17, 2),
    (5, 6, 1),
    (5, 20, 2),
    (6, 7, 1),
    (7, 8, 1),
    (7, 22, 2),
    (8, 9, 2),
    (8, 25, 1),
    (9, 10, 1),
    (10, 11, 1),
    (10, 27, 2),
    (11, 12, 1),
    (11, 29, 2),
    (12, 13, 2),
    (13, 14, 1),
    (13, 31, 1),
    (14, 15, 1),
    (14, 33, 2),
    (15, 16, 2),
    (16, 17, 1),
    (16, 35, 1),
    (17, 18, 1),
    (18, 19, 1),
    (18, 37, 2),
    (19, 20, 1),
    (19, 39, 2),
    (20, 21, 1),
    (21, 22, 1),
    (21, 41, 2),
    (22, 23, 1),
    (23, 24, 1),
    (23, 42, 2),
    (24, 25, 2),
    (24, 69, 1),
    (25, 26, 1),
    (26, 27, 1),
    (26, 70, 2),
    (27, 28, 1),
    (28, 29, 1),
    (28, 56, 2),
    (29, 30, 1),
    (30, 31, 1),
    (30, 54, 2),
    (31, 32, 2),
    (32, 33, 1),
    (32, 52, 1),
    (33, 34, 1),
    (34, 35, 1),
    (34, 50, 2),
    (35, 36, 2),
    (36, 37, 1),
    (36, 49, 1),
    (37, 38, 1),
    (38, 39, 1),
    (38, 47, 2),
    (39, 40, 1),
    (40, 41, 1),
    (40, 45, 2),
    (41, 42, 1),
    (42, 43, 1),
    (43, 44, 2),
    (43, 68, 1),
    (44, 45, 1),
    (44, 66, 1),
    (45, 46, 1),
    (46, 47, 1),
    (46, 64, 2),
    (47, 48, 1),
    (48, 49, 2),
    (48, 63, 1),
    (49, 50, 1),
    (50, 51, 1),
    (51, 52, 2),
    (51, 62, 1),
    (52, 53, 1),
    (53, 54, 1),
    (53, 61, 2),
    (54, 55, 1),
    (55, 56, 1),
    (55, 59, 2),
    (56, 57, 1),
    (57, 58, 2),
    (57, 70, 1),
    (58, 59, 1),
    (58, 67, 1),
    (59, 60, 1),
    (60, 61, 1),
    (60, 65, 2),
    (61, 62, 1),
    (62, 63, 2),
    (63, 64, 1),
    (64, 65, 1),
    (65, 66, 1),
    (66, 67, 2),
    (67, 68, 1),
    (68, 69, 2),
    (69, 70, 1),
];

pub(crate) fn name_p27_fullerene_parent(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    // P-27.1.1-.2/P-27.2.1-.3: the two source-defined fullerene parents
    // are identified from their complete cage topology. A carbon count alone
    // cannot distinguish the many fullerene isomers.
    graph.validate().map_err(invalid)?;
    for (atoms, point_group, environment, bonds) in
        [(60, "Ih", None, C60_BONDS), (70, "D5h", Some(6), C70_BONDS)]
    {
        for saturated in [false, true] {
            if graph.atoms.len() != atoms
                || graph.bonds.len() != bonds.len()
                || graph.atoms.iter().any(|atom| {
                    atom.atomic_number != 6
                        || atom.isotope.is_some()
                        || atom.formal_charge != 0
                        || atom.radical != RadicalState::None
                        || atom.implicit_hydrogens != u8::from(saturated)
                })
            {
                continue;
            }
            let candidate = fullerene_graph(atoms, bonds, saturated)?;
            if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                return fullerene_result(atoms, point_group, environment, saturated);
            }
        }
    }
    // P-27.7, PDF p. 288: numbering for other fullerene cages belongs to
    // Fullerene Nomenclature Part II and depends on symmetry plus existence
    // of a contiguous helical pathway. Do not infer those locants from atom
    // count or silently reuse the C60/C70 tables.
    if graph.atoms.iter().all(|atom| {
        atom.atomic_number == 6
            && atom.isotope.is_none()
            && atom.formal_charge == 0
            && atom.radical == RadicalState::None
    }) && graph
        .atoms
        .iter()
        .all(|atom| graph_neighbors(graph, &atom.id).len() == 3)
    {
        return Err(NamingFailure::Unsupported {
            feature: "general fullerene cage requires symmetry/helical-path numbering from Fullerene Nomenclature Part II".into(),
            rule_area: "P-27.7 other fullerene numbering classes".into(),
        });
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not the P-27 C60-Ih or C70-D5h(6) cage".into(),
        rule_area: "P-27 fullerene parent hydrides".into(),
    })
}

pub(crate) fn parse_p27_fullerene_parent(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.2.3: only the information-complete systematic spelling is
    // accepted by the preferred parser; shortened bracketed names remain
    // trivial names with a different numbering domain.
    let parent = FullereneParent::parse(name).map_err(|feature| NamingFailure::Unsupported {
        feature,
        rule_area: "P-27.2 fullerene parent names".into(),
    })?;
    let (bonds, expected_point, expected_environment) = match parent.carbon_atoms {
        60 => (C60_BONDS, "Ih", None),
        70 => (C70_BONDS, "D5h", Some(6)),
        _ => {
            return Err(NamingFailure::Unsupported {
                // P-27.7: the book explicitly sends all other cage-numbering
                // classes to Fullerene Nomenclature Part II.
                feature: "fullerene parent requires symmetry/helical-path numbering beyond the C60/C70 tables".into(),
                rule_area: "P-27.7 other fullerene numbering classes".into(),
            });
        }
    };
    if parent.point_group != expected_point
        || parent.point_group_environment != expected_environment
        || parent.ring_sizes != [5, 6]
    {
        return Err(NamingFailure::Unsupported {
            feature: "fullerene header does not match the source-defined cage".into(),
            rule_area: "P-27.2.1".into(),
        });
    }
    let graph = fullerene_graph(parent.carbon_atoms, bonds, parent.saturated)?;
    let named = name_p27_fullerene_parent(&graph)?;
    if named.name != name {
        return Err(NamingFailure::Unsupported {
            feature: format!(
                "noncanonical fullerene name; preferred form is {}",
                named.name
            ),
            rule_area: "P-27.2.3".into(),
        });
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

pub(crate) fn parse_p27_modified_fullerene(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    parse_generic_p276_three_member_fusion(name)
        .or_else(|_| parse_generic_p276_monocycle_fusion(name))
        .or_else(|_| parse_generic_p276_cyclopenta_nor(name))
        .or_else(|_| parse_generic_p276_composite_dicyclopropa_bridge(name))
        .or_else(|_| parse_generic_p276_benzeno_bridge(name))
        .or_else(|_| parse_generic_p276_repeated_etheno_nor(name))
        .or_else(|_| parse_generic_p276_simple_bridge(name))
        .or_else(|_| parse_generic_p276_fused_fluorene_spiro(name))
        .or_else(|_| parse_generic_p276_fused_cyclobuta_mixed_dispiro(name))
        .or_else(|_| parse_generic_p276_fused_dicyclopropa_dispiro(name))
        .or_else(|_| parse_generic_p276_fused_cyclopropa_spiro(name))
        .or_else(|_| parse_generic_p276_homo_spiro(name))
        .or_else(|_| parse_generic_c60_replaced_homo_cyclo_seco_nor(name))
        .or_else(|_| parse_generic_c70_replaced_homo_cyclo_seco_nor(name))
        .or_else(|_| parse_generic_c60_replaced_homo(name))
        .or_else(|_| parse_generic_c70_replaced_homo(name))
        .or_else(|_| parse_generic_c60_homo_nor(name))
        .or_else(|_| parse_generic_c70_homo_nor(name))
        .or_else(|_| parse_generic_c60_homo_seco(name))
        .or_else(|_| parse_generic_c70_homo_seco(name))
        .or_else(|_| parse_generic_c60_homo_cyclo(name))
        .or_else(|_| parse_generic_c70_homo_cyclo(name))
        .or_else(|_| parse_generic_c60_homo_cyclo_seco_nor(name))
        .or_else(|_| parse_generic_c70_homo_cyclo_seco_nor(name))
        .or_else(|_| parse_generic_c60_homo(name))
        .or_else(|_| parse_generic_c70_homo(name))
        .or_else(|_| parse_generic_c60_seco_nor(name))
        .or_else(|_| parse_generic_c70_seco_nor(name))
        .or_else(|_| parse_generic_c60_seco(name))
        .or_else(|_| parse_generic_c70_seco(name))
        .or_else(|_| parse_generic_c60_cyclo_seco_nor(name))
        .or_else(|_| parse_generic_c70_cyclo_seco_nor(name))
        .or_else(|_| parse_generic_c60_cyclo_nor(name))
        .or_else(|_| parse_generic_c70_cyclo_nor(name))
        .or_else(|_| parse_generic_c60_replacement_nor(name))
        .or_else(|_| parse_generic_c70_replacement_nor(name))
        .or_else(|_| parse_generic_c60_replacement_seco(name))
        .or_else(|_| parse_generic_c70_replacement_seco(name))
        .or_else(|_| parse_generic_c60_replacement_cyclo(name))
        .or_else(|_| parse_generic_c70_replacement_cyclo(name))
        .or_else(|_| parse_generic_c60_replacement_fullerane(name))
        .or_else(|_| parse_generic_c70_replacement_fullerane(name))
        .or_else(|_| parse_generic_c60_nor(name))
        .or_else(|_| parse_generic_c70_nor(name))
        .or_else(|_| parse_generic_c60_replacement(name))
        .or_else(|_| parse_generic_c70_replacement(name))
}

pub(crate) fn name_p27_modified_fullerene(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if !has_fullerene_cage_degree_profile(graph) {
        return Err(unsupported_modified(
            "graph lacks the predominantly trivalent cage topology required by P-27",
        ));
    }
    // P-27.4.3/P-27.4.5 and P-52.2.6.3-.4: unchanged-atom-count seco
    // graphs and the common seconor combination have a much narrower
    // structural search than the later P-27.6 fusion/spiro recognizers.
    // Select these exact operations first so ordinary source examples do
    // not traverse every more elaborate cage-derivative grammar.
    for (recognizer, modifier_class) in [
        (
            name_generic_c60_seco_nor as fn(&ChemicalGraphV1) -> Result<String, NamingFailure>,
            "seco-nor",
        ),
        (name_generic_c70_seco_nor, "seco-nor"),
        (name_generic_c60_seco, "seco"),
        (name_generic_c70_seco, "seco"),
    ] {
        if let Ok(name) = recognizer(graph) {
            return Ok(NamingResult {
                name,
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: modified_decisions(modifier_class),
                warnings: Vec::new(),
            });
        }
    }
    if let Ok(name) = name_generic_p276_three_member_fusion(graph) {
        let decisions = modified_decisions(&name);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_p276_monocycle_fusion(graph) {
        return Ok(NamingResult {
            name: name.clone(),
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions(&name),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_p276_cyclopenta_nor(graph) {
        let decisions = modified_decisions(&name);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_p276_composite_dicyclopropa_bridge(graph) {
        let decisions = modified_decisions(&name);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_p276_benzeno_bridge(graph) {
        let decisions = modified_decisions(&name);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_p276_simple_bridge(graph) {
        let decisions = modified_decisions(&name);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_p276_repeated_etheno_nor(graph) {
        let decisions = modified_decisions(&name);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_p276_fused_fluorene_spiro(graph) {
        let decisions = modified_decisions(&name);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_p276_fused_cyclobuta_mixed_dispiro(graph) {
        let decisions = modified_decisions(&name);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_p276_fused_dicyclopropa_dispiro(graph) {
        let decisions = modified_decisions(&name);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_p276_fused_cyclopropa_spiro(graph) {
        let decisions = modified_decisions(&name);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_p276_homo_spiro(graph) {
        let decisions = modified_decisions(&name);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c60_replaced_homo_cyclo_seco_nor(graph) {
        let decisions = modified_decisions(&name);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c70_replaced_homo_cyclo_seco_nor(graph) {
        let decisions = modified_decisions(&name);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c60_replaced_homo(graph) {
        let decisions = modified_decisions(&name);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c70_replaced_homo(graph) {
        let decisions = modified_decisions(&name);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c60_homo_nor(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("homo-nor"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c70_homo_nor(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("homo-nor"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c60_homo_seco(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("homo-seco"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c70_homo_seco(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("homo-seco"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c60_homo_cyclo(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("homo-cyclo"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c70_homo_cyclo(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("homo-cyclo"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c60_homo_cyclo_seco_nor(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("homo-cyclo-seco-nor"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c70_homo_cyclo_seco_nor(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("homo-cyclo-seco-nor"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c60_homo(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("homo"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c70_homo(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("homo"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c60_seco_nor(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("seco-nor"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c70_seco_nor(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("seco-nor"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c60_seco(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("seco"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c70_seco(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("seco"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c60_cyclo_seco_nor(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("cyclo-seco-nor"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c70_cyclo_seco_nor(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("cyclo-seco-nor"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c60_cyclo_nor(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("cyclo-nor"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c70_cyclo_nor(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("cyclo-nor"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c60_replacement_nor(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("replacement-nor"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c70_replacement_nor(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("replacement-nor"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c60_replacement_seco(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("replacement-seco"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c70_replacement_seco(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("replacement-seco"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c60_replacement_cyclo(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("replacement-cyclo"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c70_replacement_cyclo(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: modified_decisions("replacement-cyclo"),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c60_replacement_fullerane(graph) {
        let all_hetero = graph.atoms.iter().all(|atom| atom.atomic_number != 6);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            // P-27.5.1/P-12.2: an all-hetero replacement parent is
            // preselected, represented by the public API's systematic kind,
            // rather than being mislabeled as an organic PIN.
            kind: if all_hetero {
                NameKind::Systematic
            } else {
                NameKind::Preferred
            },
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: replacement_decisions("replacement fullerane", all_hetero),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c70_replacement_fullerane(graph) {
        let all_hetero = graph.atoms.iter().all(|atom| atom.atomic_number != 6);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: if all_hetero {
                NameKind::Systematic
            } else {
                NameKind::Preferred
            },
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: replacement_decisions("replacement fullerane", all_hetero),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c60_replacement(graph) {
        let all_hetero = graph.atoms.iter().all(|atom| atom.atomic_number != 6);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: if all_hetero {
                NameKind::Systematic
            } else {
                NameKind::Preferred
            },
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: replacement_decisions("sila", all_hetero),
            warnings: Vec::new(),
        });
    }
    if let Ok(name) = name_generic_c70_replacement(graph) {
        let all_hetero = graph.atoms.iter().all(|atom| atom.atomic_number != 6);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: if all_hetero {
                NameKind::Systematic
            } else {
                NameKind::Preferred
            },
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: replacement_decisions("sila", all_hetero),
            warnings: Vec::new(),
        });
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not an implemented P-27.4-P-27.6 modified fullerene".into(),
        rule_area: "P-27.4-P-27.6 modified fullerenes".into(),
    })
}

pub(crate) fn name_p27_nor_fullerene(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    // P-27.4.2 refers preferred-name selection to P-52.2.6.1-.2 (PDF p. 450):
    // a C60 fragment receives a modified-fullerene PIN only if it retains at
    // least 31 carbon atoms AND at least 11 of the parent's five-/six-membered
    // rings. Both conditions are structural; deletion count alone is not a
    // valid substitute.
    graph.validate().map_err(invalid)?;
    if !has_fullerene_cage_degree_profile(graph) {
        return Err(unsupported_modified(
            "graph lacks the predominantly trivalent cage topology required by P-27",
        ));
    }
    let name = if graph.atoms.len() < 60 {
        if !fullerene_fragment_meets_pin_threshold(graph, FullerenePinBase::C60)? {
            return Err(unsupported_modified(
                "P-52.2.6 requires a fused or bridged fused ring PIN for this C60 fragment",
            ));
        }
        name_generic_c60_nor(graph)?
    } else if graph.atoms.len() < 70 {
        // P-52.2.6.1, PDF p. 450: the corresponding C70 boundary is at least
        // 36 retained atoms and 13 retained five-/six-membered parent rings.
        if !fullerene_fragment_meets_pin_threshold(graph, FullerenePinBase::C70)? {
            return Err(unsupported_modified(
                "P-52.2.6 requires a fused or bridged fused ring PIN for this C70 fragment",
            ));
        }
        name_generic_c70_nor(graph)?
    } else {
        return Err(unsupported_modified(
            "P-27.4.2 nor requires a proper C60 or C70 parent subgraph",
        ));
    };
    Ok(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: modified_decisions("nor"),
        warnings: Vec::new(),
    })
}

fn has_fullerene_cage_degree_profile(graph: &ChemicalGraphV1) -> bool {
    // P-27.1/P-27.4: the parent is a closed trivalent fullerene cage.
    // Nor, seco, homo, replacement, and added-ring operations may alter a
    // bounded set of sites, but they do not turn an ordinary chain/ring
    // assembly into a fullerene candidate. This necessary gate prevents the
    // C60 embedding search from running on unrelated P-26 phanes.
    if graph.atoms.len() < 31 {
        return false;
    }
    let degree_at_least_three = graph
        .atoms
        .iter()
        .filter(|atom| {
            graph
                .bonds
                .iter()
                .filter(|bond| bond.atoms.contains(&atom.id))
                .count()
                >= 3
        })
        .count();
    degree_at_least_three * 2 >= graph.atoms.len()
}

fn fullerene_fragment_meets_pin_threshold(
    graph: &ChemicalGraphV1,
    parent: FullerenePinBase,
) -> Result<bool, NamingFailure> {
    // P-52.2.6.1-.3, PDF pp. 450-452: nor, seco, and seconor names are PINs
    // only when the fragment keeps more than half of the parent atoms and at
    // least one third of its five-/six-membered rings. The explicit integer
    // boundaries are C60: 31 atoms/11 rings and C70: 36 atoms/13 rings.
    if graph.atoms.len() > parent.atom_count() {
        return Ok(false);
    }
    let base = fullerene_graph(parent.atom_count(), parent.bonds(), false)?;
    let parent_rings = fullerene_five_six_membered_rings(parent);
    let actual_adjacency = graph_adjacency(graph);
    Ok(c60_subgraph_assignments(graph, &base, false)?
        .into_iter()
        .any(|mapping| {
            mapping_meets_fullerene_pin_threshold(
                graph,
                &mapping,
                &actual_adjacency,
                &parent_rings,
                parent,
            )
        }))
}

fn mapping_meets_fullerene_pin_threshold(
    graph: &ChemicalGraphV1,
    mapping: &[usize],
    actual_adjacency: &[HashSet<usize>],
    parent_rings: &[Vec<usize>],
    parent: FullerenePinBase,
) -> bool {
    let inverse = mapping
        .iter()
        .copied()
        .enumerate()
        .map(|(actual, parent)| (parent, actual))
        .collect::<HashMap<_, _>>();
    let intact_rings = parent_rings
        .iter()
        .filter(|ring| {
            if !ring.iter().all(|atom| inverse.contains_key(atom)) {
                return false;
            }
            ring.iter()
                .enumerate()
                .map(|(index, atom)| {
                    ring.iter()
                        .skip(index + 1)
                        .filter(|other| actual_adjacency[inverse[atom]].contains(&inverse[other]))
                        .count()
                })
                .sum::<usize>()
                == ring.len()
        })
        .count();
    p52_2_6_modified_fullerene_name_is_pin(parent.preferred_base(), graph.atoms.len(), intact_rings)
}

#[cfg(test)]
fn c60_five_six_membered_rings() -> Vec<Vec<usize>> {
    fullerene_five_six_membered_rings(FullerenePinBase::C60)
}

#[cfg(test)]
fn c70_five_six_membered_rings() -> Vec<Vec<usize>> {
    fullerene_five_six_membered_rings(FullerenePinBase::C70)
}

fn fullerene_five_six_membered_rings(parent: FullerenePinBase) -> Vec<Vec<usize>> {
    // P-27.2.1/P-52.2.6.1: enumerate the chordless five- and six-cycles of
    // the complete parent topology. For these cubic planar cages they are
    // exactly the 32 C60 faces or 37 C70 faces used by P-52.2.6.
    let mut adjacency = vec![std::collections::HashSet::new(); parent.atom_count()];
    for (left, right, _) in parent.bonds() {
        adjacency[left - 1].insert(right - 1);
        adjacency[right - 1].insert(left - 1);
    }
    let mut rings = std::collections::BTreeSet::new();
    fn visit(
        start: usize,
        current: usize,
        adjacency: &[std::collections::HashSet<usize>],
        path: &mut Vec<usize>,
        rings: &mut std::collections::BTreeSet<Vec<usize>>,
    ) {
        for &next in &adjacency[current] {
            if next == start && matches!(path.len(), 5 | 6) {
                let internal_edges = path
                    .iter()
                    .enumerate()
                    .map(|(index, atom)| {
                        path.iter()
                            .skip(index + 1)
                            .filter(|other| adjacency[*atom].contains(other))
                            .count()
                    })
                    .sum::<usize>();
                if internal_edges == path.len() {
                    let mut ring = path.clone();
                    ring.sort_unstable();
                    rings.insert(ring);
                }
            } else if path.len() < 6 && next > start && !path.contains(&next) {
                path.push(next);
                visit(start, next, adjacency, path, rings);
                path.pop();
            }
        }
    }
    for start in 0..parent.atom_count() {
        visit(start, start, &adjacency, &mut vec![start], &mut rings);
    }
    rings.into_iter().collect()
}

fn parse_generic_c60_homo(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    parse_generic_homo_parent(name, "(C60-Ih)[5,6]fullerene", 60, C60_BONDS, "C60")
}

fn parse_generic_c70_homo(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    parse_generic_homo_parent(name, "(C70-D5h(6))[5,6]fullerene", 70, C70_BONDS, "C70")
}

fn parse_generic_homo_parent(
    name: &str,
    parent_suffix: &str,
    parent_atoms: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.4.1, PDF pp. 280-281: `homo` replaces a cited fullerene bond by
    // one or more methylenes. The parent locants are retained in x(y)a,
    // x(y)b ... compound locants and di/tri/... counts every insertion.
    let stem = name
        .strip_suffix(parent_suffix)
        .ok_or_else(|| unsupported_modified(name))?;
    let (body, homo_term) = stem
        .rsplit_once('-')
        .ok_or_else(|| unsupported_modified(name))?;
    let expected = if homo_term == "homo" {
        1
    } else {
        let multiplier = homo_term
            .strip_suffix("homo")
            .ok_or_else(|| unsupported_modified(name))?;
        parse_basic_numerical_term(multiplier).map_err(invalid)?
    };
    let (hydrogen, operation) = body
        .split_once('-')
        .ok_or_else(|| invalid("P-27.4.1 homo name lacks its indicated-H descriptor".into()))?;
    let hydrogen_locants = hydrogen
        .split(',')
        .map(|locant| {
            locant
                .strip_suffix('H')
                .ok_or_else(|| invalid("P-27.4.1 homo methylene requires indicated H".into()))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let operation_locants = operation.split(',').collect::<Vec<_>>();
    if hydrogen_locants != operation_locants || operation_locants.len() != expected {
        return Err(invalid(
            "P-27.4.1 indicated-H locants and homo multiplier must match every insertion".into(),
        ));
    }
    let operations = operation_locants
        .iter()
        .map(|locant| parse_homo_compound_locant_for(locant, parent_bonds, parent_label))
        .collect::<Result<Vec<_>, _>>()?;
    let mut grouped = std::collections::BTreeMap::<(usize, usize), Vec<char>>::new();
    for (left, right, letter) in operations {
        grouped.entry((left, right)).or_default().push(letter);
    }
    let mut graph = fullerene_graph(parent_atoms, parent_bonds, false)?;
    let mut excluded = Vec::new();
    for ((left, right), mut letters) in grouped {
        letters.sort_unstable();
        for (offset, letter) in letters.iter().enumerate() {
            let expected_letter = char::from_u32('a' as u32 + offset as u32)
                .ok_or_else(|| invalid("P-27.4.1 homo locant letter is outside a-z".into()))?;
            if *letter != expected_letter {
                return Err(invalid(
                    "P-27.4.1 repeated insertion letters must start at a without gaps".into(),
                ));
            }
        }
        remove_bond(&mut graph, &format!("a{left}"), &format!("a{right}"))?;
        let mut path = vec![format!("a{left}")];
        for letter in letters {
            let id = format!("homo{left}_{right}_{letter}");
            push_atom(&mut graph, &id, 6, 2);
            excluded.push(id.clone());
            path.push(id);
        }
        path.push(format!("a{right}"));
        let refs = path.iter().map(String::as_str).collect::<Vec<_>>();
        add_path(&mut graph, &refs)?;
    }
    assign_kekule_matching(&mut graph, &excluded)?;
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    let canonical_name = name_generic_homo_parent(
        &graph,
        parent_atoms,
        parent_bonds,
        parent_suffix,
        parent_label,
    )?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.4.1 homo name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions("homo"),
    })
}

fn name_generic_c60_homo(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    name_generic_homo_parent(graph, 60, C60_BONDS, "(C60-Ih)[5,6]fullerene", "C60")
}

fn name_generic_c70_homo(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    name_generic_homo_parent(graph, 70, C70_BONDS, "(C70-D5h(6))[5,6]fullerene", "C70")
}

fn name_generic_homo_parent(
    graph: &ChemicalGraphV1,
    parent_atoms: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
) -> Result<String, NamingFailure> {
    // P-27.4.1/P-27.4.5, PDF pp. 280-284: contract every maximal path of
    // inserted methylenes to its parent cage bond, then compare the complete
    // set of compound locants over every C60 symmetry mapping.
    if graph.atoms.len() <= parent_atoms
        || graph.bonds.len() != parent_bonds.len() + graph.atoms.len() - parent_atoms
    {
        return Err(unsupported_modified(format!(
            "P-27.4.1 homo {parent_label} requires one or more inserted methylenes"
        )));
    }
    let base = fullerene_graph(parent_atoms, parent_bonds, false)?;
    let inserted = graph
        .atoms
        .iter()
        .filter(|atom| {
            atom.atomic_number == 6
                && atom.formal_charge == 0
                && atom.radical == RadicalState::None
                && atom.implicit_hydrogens == 2
                && graph_neighbors(graph, &atom.id).len() == 2
        })
        .map(|atom| atom.id.clone())
        .collect::<std::collections::HashSet<_>>();
    if inserted.len() != graph.atoms.len() - parent_atoms {
        return Err(unsupported_modified(
            "P-27.4.1 inserted homo atoms must be neutral degree-two methylenes",
        ));
    }
    let mut pending = inserted.clone();
    let mut paths = Vec::<(String, String, usize)>::new();
    while let Some(start) = pending.iter().next().cloned() {
        let mut stack = vec![start];
        let mut component = std::collections::HashSet::new();
        while let Some(current) = stack.pop() {
            if !component.insert(current.clone()) {
                continue;
            }
            for neighbor in graph_neighbors(graph, &current) {
                if inserted.contains(&neighbor) && !component.contains(&neighbor) {
                    stack.push(neighbor);
                }
            }
        }
        for id in &component {
            pending.remove(id);
        }
        let mut endpoints = component
            .iter()
            .flat_map(|id| graph_neighbors(graph, id))
            .filter(|neighbor| !component.contains(neighbor))
            .collect::<Vec<_>>();
        endpoints.sort();
        endpoints.dedup();
        if endpoints.len() != 2 {
            return Err(unsupported_modified(
                "P-27.4.1 each methylene path must connect two cage atoms",
            ));
        }
        paths.push((endpoints[0].clone(), endpoints[1].clone(), component.len()));
    }
    let mut recovered = graph.clone();
    let inserted_refs = inserted.iter().map(String::as_str).collect::<Vec<_>>();
    remove_atoms(&mut recovered, &inserted_refs)?;
    for (left, right, _) in &paths {
        add_single_bond(&mut recovered, left, right)?;
    }
    // P-27.4.1 numbering is a property of the recovered cage, never of
    // storage order or caller ids. Enumerate the small fullerene
    // automorphism family with the cage-topology search while preserving
    // atom attributes; a particular Kekule bond matching does not number
    // the fullerene vertices.
    let mappings = fullerene_parent_assignments(parent_atoms, &base, &recovered)?;
    let recovered_index = recovered
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<std::collections::HashMap<_, _>>();
    let mut candidates = mappings
        .into_iter()
        .map(|mapping| {
            let mut operations = Vec::new();
            for (left, right, count) in &paths {
                let mut pair = [left, right].map(|id| {
                    let actual = recovered_index[id.as_str()];
                    mapping
                        .iter()
                        .position(|mapped| *mapped == actual)
                        .expect("C60 mapping contains path endpoint")
                        + 1
                });
                pair.sort_unstable();
                for offset in 0..*count {
                    operations.push((pair[0], pair[1], offset));
                }
            }
            operations.sort_unstable();
            operations
        })
        .collect::<Vec<_>>();
    candidates.sort();
    let operations = candidates
        .into_iter()
        .next()
        .ok_or_else(|| unsupported_modified("contracted homo graph is not C60"))?;
    let locants = operations
        .iter()
        .map(|(left, right, offset)| {
            let letter = char::from_u32('a' as u32 + *offset as u32)
                .ok_or_else(|| unsupported_modified("P-27.4.1 homo locant exceeds z"))?;
            Ok(format!("{left}({right}){letter}"))
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    let hydrogens = locants
        .iter()
        .map(|locant| format!("{locant}H"))
        .collect::<Vec<_>>()
        .join(",");
    let multiplier = if locants.len() == 1 {
        String::new()
    } else {
        basic_numerical_term(locants.len()).map_err(invalid)?
    };
    Ok(format!(
        "{hydrogens}-{}-{multiplier}homo{parent_suffix}",
        locants.join(","),
    ))
}

fn parse_generic_c60_homo_nor(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.4.5, PDF p. 282: homo is cited before nor, while nor receives
    // lowest locants first. The inserted homo locants remain available to
    // later operations but cannot cite an atom deleted by nor.
    parse_generic_homo_nor_parent(
        name,
        "(C60-Ih)[5,6]fullerene",
        60,
        C60_BONDS,
        "C60",
        FullerenePinBase::C60,
    )
}

fn parse_generic_c70_homo_nor(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    parse_generic_homo_nor_parent(
        name,
        "(C70-D5h(6))[5,6]fullerene",
        70,
        C70_BONDS,
        "C70",
        FullerenePinBase::C70,
    )
}

fn parse_generic_homo_nor_parent(
    name: &str,
    cage: &str,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<P27FullereneParse, NamingFailure> {
    let body = name
        .strip_suffix(cage)
        .ok_or_else(|| unsupported_modified(name))?;
    let marker = body
        .find("homo-")
        .ok_or_else(|| unsupported_modified(name))?;
    let homo_end = marker + "homo".len();
    let homo_name = format!("{}{}", &body[..homo_end], cage);
    let nor = parse_nor_operation_for(&body[homo_end + 1..], atom_count, parent_label)?;
    let homo_operations = parse_rendered_homo_operations_for(&homo_name, cage)?;
    if homo_operations
        .iter()
        .any(|(left, right, _)| nor.contains(left) || nor.contains(right))
    {
        return Err(invalid(
            "P-27.4.5 homo endpoints must survive the preceding nor operation".into(),
        ));
    }
    let graph = homo_nor_parent_graph(
        atom_count,
        parent_bonds,
        cage,
        parent_label,
        &homo_operations,
        &nor,
    )?;
    let parsed = P27FullereneParse {
        graph,
        canonical_name: name.to_owned(),
        decisions: modified_decisions("homo-nor"),
    };
    let canonical_name = name_generic_homo_nor_parent(
        &parsed.graph,
        atom_count,
        parent_bonds,
        cage,
        parent_label,
        pin_base,
    )?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.4.5 homo/nor name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph: parsed.graph,
        canonical_name,
        decisions: modified_decisions("homo-nor"),
    })
}

fn homo_nor_parent_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
    homo_operations: &[(usize, usize, usize)],
    nor: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let homo_name = format!(
        "{}{parent_suffix}",
        render_c60_homo_operations(homo_operations)?
    );
    let mut graph = parse_generic_homo_parent(
        &homo_name,
        parent_suffix,
        atom_count,
        parent_bonds,
        parent_label,
    )?
    .graph;
    let ids = nor
        .iter()
        .map(|locant| format!("a{locant}"))
        .collect::<Vec<_>>();
    remove_atoms(
        &mut graph,
        &ids.iter().map(String::as_str).collect::<Vec<_>>(),
    )?;
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    let inserted = homo_operations
        .iter()
        .map(|(left, right, offset)| {
            let letter = char::from_u32('a' as u32 + *offset as u32)
                .expect("validated homo offset is an ASCII letter");
            format!("homo{left}_{right}_{letter}")
        })
        .collect::<Vec<_>>();
    assign_kekule_with_required_saturated_atoms(&mut graph, &inserted)?;
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn parse_rendered_homo_operations_for(
    name: &str,
    parent_suffix: &str,
) -> Result<Vec<(usize, usize, usize)>, NamingFailure> {
    let stem = name
        .strip_suffix(parent_suffix)
        .ok_or_else(|| unsupported_modified(name))?;
    let (body, _) = stem
        .rsplit_once('-')
        .ok_or_else(|| unsupported_modified(name))?;
    let (_, operation) = body
        .split_once('-')
        .ok_or_else(|| invalid("P-27.4.1 homo operation locants are absent".into()))?;
    let mut grouped = HashMap::<(usize, usize), usize>::new();
    let mut output = Vec::new();
    for locant in operation.split(',') {
        let (left, right, letter) = parse_homo_compound_locant(locant)?;
        let offset = usize::try_from(letter as u32 - 'a' as u32)
            .map_err(|_| invalid("P-27.4.1 homo letter is invalid".into()))?;
        let expected = grouped.entry((left, right)).or_default();
        if offset != *expected {
            return Err(invalid(
                "P-27.4.1 homo letters must be consecutive for each bond".into(),
            ));
        }
        *expected += 1;
        output.push((left, right, offset));
    }
    output.sort_unstable();
    Ok(output)
}

fn render_c60_homo_operations(
    operations: &[(usize, usize, usize)],
) -> Result<String, NamingFailure> {
    let locants = operations
        .iter()
        .map(|(left, right, offset)| {
            let letter = char::from_u32('a' as u32 + *offset as u32)
                .ok_or_else(|| unsupported_modified("P-27.4.1 homo locant exceeds z"))?;
            Ok(format!("{left}({right}){letter}"))
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    let hydrogens = locants
        .iter()
        .map(|locant| format!("{locant}H"))
        .collect::<Vec<_>>()
        .join(",");
    let multiplier = if locants.len() == 1 {
        String::new()
    } else {
        basic_numerical_term(locants.len()).map_err(invalid)?
    };
    Ok(format!(
        "{hydrogens}-{}-{multiplier}homo",
        locants.join(",")
    ))
}

fn parse_generic_c60_homo_seco(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.4.5, PDF pp. 282-283: seco is cited before homo, but homo
    // compound locants are assigned before the seco locant pairs.
    parse_generic_homo_seco_parent(
        name,
        "(C60-Ih)[5,6]fullerene",
        60,
        C60_BONDS,
        "C60",
        FullerenePinBase::C60,
    )
}

fn parse_generic_c70_homo_seco(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    parse_generic_homo_seco_parent(
        name,
        "(C70-D5h(6))[5,6]fullerene",
        70,
        C70_BONDS,
        "C70",
        FullerenePinBase::C70,
    )
}

fn parse_generic_homo_seco_parent(
    name: &str,
    cage: &str,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<P27FullereneParse, NamingFailure> {
    let body = name
        .strip_suffix(cage)
        .ok_or_else(|| unsupported_modified(name))?;
    let (hydrogen, operations) = body
        .split_once('-')
        .ok_or_else(|| unsupported_modified(name))?;
    let marker = operations
        .find("seco-")
        .ok_or_else(|| unsupported_modified(name))?;
    let seco_end = marker + "seco".len();
    let seco = parse_seco_operation_for(&operations[..seco_end], parent_bonds, parent_label)?;
    let homo_operation = &operations[seco_end + 1..];
    let homo_name = format!("{hydrogen}-{homo_operation}{cage}");
    let homo = parse_rendered_homo_operations_for(&homo_name, cage)?;
    if seco
        .iter()
        .any(|pair| homo.iter().any(|(left, right, _)| pair == &[*left, *right]))
    {
        return Err(invalid(
            "P-27.4.5 a parent bond replaced by homo cannot also be cleaved by seco".into(),
        ));
    }
    let graph = homo_seco_parent_graph(atom_count, parent_bonds, cage, parent_label, &homo, &seco)?;
    let canonical_name = name_generic_homo_seco_parent(
        &graph,
        atom_count,
        parent_bonds,
        cage,
        parent_label,
        pin_base,
    )?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.4.5 seco/homo name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions("homo-seco"),
    })
}

fn homo_seco_parent_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
    homo: &[(usize, usize, usize)],
    seco: &[[usize; 2]],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let homo_name = format!("{}{parent_suffix}", render_c60_homo_operations(homo)?);
    let mut graph = parse_generic_homo_parent(
        &homo_name,
        parent_suffix,
        atom_count,
        parent_bonds,
        parent_label,
    )?
    .graph;
    for [left, right] in seco {
        remove_bond(&mut graph, &format!("a{left}"), &format!("a{right}"))?;
    }
    let inserted = homo
        .iter()
        .map(|(left, right, offset)| {
            let letter = char::from_u32('a' as u32 + *offset as u32)
                .expect("validated homo offset is an ASCII letter");
            format!("homo{left}_{right}_{letter}")
        })
        .collect::<Vec<_>>();
    assign_kekule_matching(&mut graph, &inserted)?;
    for id in &inserted {
        let bond_order_sum = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(id))
            .map(|bond| match bond.kind {
                BondKind::Single => 1usize,
                BondKind::Double => 2,
                _ => 0,
            })
            .sum::<usize>();
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *id)
            .expect("homo insertion survives seco")
            .implicit_hydrogens = (4usize.saturating_sub(bond_order_sum)) as u8;
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn name_generic_c60_homo_seco(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-27.4.5: contract inserted methylene paths, identify missing retained
    // C60 bonds as seco operations, compare homo locants before seco pairs,
    // then reverse those terms for citation.
    name_generic_homo_seco_parent(
        graph,
        60,
        C60_BONDS,
        "(C60-Ih)[5,6]fullerene",
        "C60",
        FullerenePinBase::C60,
    )
}

fn name_generic_c70_homo_seco(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    name_generic_homo_seco_parent(
        graph,
        70,
        C70_BONDS,
        "(C70-D5h(6))[5,6]fullerene",
        "C70",
        FullerenePinBase::C70,
    )
}

fn name_generic_homo_seco_parent(
    graph: &ChemicalGraphV1,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<String, NamingFailure> {
    if graph.atoms.len() <= atom_count {
        return Err(unsupported_modified(
            "P-27.4.5 homo/seco requires at least one inserted methylene",
        ));
    }
    let inserted = graph
        .atoms
        .iter()
        .filter(|atom| {
            atom.atomic_number == 6
                && atom.formal_charge == 0
                && atom.radical == RadicalState::None
                && atom.implicit_hydrogens == 2
                && graph_neighbors(graph, &atom.id).len() == 2
        })
        .map(|atom| atom.id.clone())
        .collect::<HashSet<_>>();
    if inserted.len() != graph.atoms.len() - atom_count {
        return Err(unsupported_modified(
            "P-27.4.5 homo/seco inserted atoms are not identifiable methylene paths",
        ));
    }
    let mut pending = inserted.clone();
    let mut paths = Vec::<(String, String, usize)>::new();
    while let Some(start) = pending.iter().next().cloned() {
        let mut stack = vec![start];
        let mut component = HashSet::new();
        while let Some(current) = stack.pop() {
            if !component.insert(current.clone()) {
                continue;
            }
            for neighbor in graph_neighbors(graph, &current) {
                if inserted.contains(&neighbor) && !component.contains(&neighbor) {
                    stack.push(neighbor);
                }
            }
        }
        for id in &component {
            pending.remove(id);
        }
        let mut endpoints = component
            .iter()
            .flat_map(|id| graph_neighbors(graph, id))
            .filter(|neighbor| !component.contains(neighbor))
            .collect::<Vec<_>>();
        endpoints.sort();
        endpoints.dedup();
        if endpoints.len() != 2 {
            return Err(unsupported_modified(
                "P-27.4.5 homo path must join two surviving cage atoms",
            ));
        }
        paths.push((endpoints[0].clone(), endpoints[1].clone(), component.len()));
    }
    let mut recovered = graph.clone();
    remove_atoms(
        &mut recovered,
        &inserted.iter().map(String::as_str).collect::<Vec<_>>(),
    )?;
    for (left, right, _) in &paths {
        add_single_bond(&mut recovered, left, right)?;
    }
    let base = fullerene_graph(atom_count, parent_bonds, false)?;
    let mappings = spanning_c60_assignments(&recovered, &base)?;
    let recovered_index = recovered
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let adjacency = graph_adjacency(&recovered);
    let parent_rings = fullerene_five_six_membered_rings(pin_base);
    let mut candidates = Vec::<(Vec<(usize, usize, usize)>, Vec<[usize; 2]>)>::new();
    for mapping in mappings {
        if !mapping_meets_fullerene_pin_threshold(
            &recovered,
            &mapping,
            &adjacency,
            &parent_rings,
            pin_base,
        ) {
            continue;
        }
        let mut homo = Vec::new();
        for (left, right, count) in &paths {
            let mut pair = [
                mapping[recovered_index[left.as_str()]] + 1,
                mapping[recovered_index[right.as_str()]] + 1,
            ];
            pair.sort_unstable();
            for offset in 0..*count {
                homo.push((pair[0], pair[1], offset));
            }
        }
        homo.sort_unstable();
        let mut inverse = vec![0usize; atom_count];
        for (actual, parent) in mapping.iter().copied().enumerate() {
            inverse[parent] = actual;
        }
        let mut seco = parent_bonds
            .iter()
            .filter_map(|(left, right, _)| {
                (!adjacency[inverse[left - 1]].contains(&inverse[right - 1]))
                    .then_some([*left, *right])
            })
            .collect::<Vec<_>>();
        seco.iter_mut().for_each(|pair| pair.sort_unstable());
        seco.sort_unstable();
        if !seco.is_empty()
            && homo_seco_parent_graph(
                atom_count,
                parent_bonds,
                parent_suffix,
                parent_label,
                &homo,
                &seco,
            )
            .and_then(|rebuilt| rebuilt.is_isomorphic_to(graph).map_err(invalid))
            .unwrap_or(false)
        {
            candidates.push((homo, seco));
        }
    }
    candidates.sort();
    candidates.dedup();
    let (homo, seco) = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified(format!(
            "graph is not a recoverable P-27.4.5 homo/seco {parent_label}"
        ))
    })?;
    let rendered_homo = render_c60_homo_operations(&homo)?;
    let (hydrogen, homo_operation) = rendered_homo
        .split_once('-')
        .expect("rendered homo operation includes indicated hydrogen");
    Ok(format!(
        "{hydrogen}-{}-{homo_operation}{parent_suffix}",
        render_c60_seco_operation(&seco)?
    ))
}

fn parse_homo_or_cage_locant_for(
    value: &str,
    homo: &[(usize, usize, usize)],
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
) -> Result<(String, (usize, usize, usize)), NamingFailure> {
    if let Ok(locant) = value.parse::<usize>() {
        if !(1..=atom_count).contains(&locant) {
            return Err(invalid(format!(
                "P-27.4.5 cyclo cage locant is outside 1-{atom_count}"
            )));
        }
        return Ok((format!("a{locant}"), (locant, 0, 0)));
    }
    let (left, right, letter) = parse_homo_compound_locant_for(value, parent_bonds, parent_label)?;
    let offset = (letter as u32 - 'a' as u32) as usize;
    if !homo.contains(&(left, right, offset)) {
        return Err(invalid(
            "P-27.4.5 cyclo compound locant is not created by homo".into(),
        ));
    }
    Ok((
        format!("homo{left}_{right}_{letter}"),
        (left, right, offset + 1),
    ))
}

fn render_homo_or_cage_locant(key: (usize, usize, usize)) -> Result<String, NamingFailure> {
    if key.1 == 0 {
        return Ok(key.0.to_string());
    }
    let letter = char::from_u32('a' as u32 + (key.2 - 1) as u32)
        .ok_or_else(|| invalid("P-27.4.5 homo compound locant exceeds z".into()))?;
    Ok(format!("{}({}){letter}", key.0, key.1))
}

fn parse_generic_c60_homo_cyclo(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.4.5, PDF p. 282: homo locants are assigned before cyclo because
    // the new compound locants may themselves be cyclo endpoints; citation
    // reverses the two prefixes.
    parse_generic_homo_cyclo_parent(name, "(C60-Ih)[5,6]fullerene", 60, C60_BONDS, "C60")
}

fn parse_generic_c70_homo_cyclo(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    parse_generic_homo_cyclo_parent(name, "(C70-D5h(6))[5,6]fullerene", 70, C70_BONDS, "C70")
}

fn parse_generic_homo_cyclo_parent(
    name: &str,
    cage: &str,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
) -> Result<P27FullereneParse, NamingFailure> {
    let body = name
        .strip_suffix(cage)
        .ok_or_else(|| unsupported_modified(name))?;
    let (hydrogen, remainder) = body
        .split_once('-')
        .ok_or_else(|| unsupported_modified(name))?;
    let (endpoints, homo_operation) = remainder
        .split_once("-cyclo-")
        .ok_or_else(|| unsupported_modified(name))?;
    let homo_name = format!("{hydrogen}-{homo_operation}{cage}");
    let homo = parse_rendered_homo_operations_for(&homo_name, cage)?;
    let mut endpoint_ids = endpoints
        .split(',')
        .map(|value| {
            parse_homo_or_cage_locant_for(value, &homo, atom_count, parent_bonds, parent_label)
        })
        .collect::<Result<Vec<_>, _>>()?;
    if endpoint_ids.len() != 2 || endpoint_ids[0].1 >= endpoint_ids[1].1 {
        return Err(invalid(
            "P-27.4.5 cyclo requires two distinct ascending locants".into(),
        ));
    }
    let graph = homo_cyclo_parent_graph(
        atom_count,
        parent_bonds,
        cage,
        parent_label,
        &homo,
        [endpoint_ids.remove(0).0, endpoint_ids.remove(0).0],
    )?;
    let canonical_name =
        name_generic_homo_cyclo_parent(&graph, atom_count, parent_bonds, cage, parent_label)?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.4.5 homo/cyclo name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions("homo-cyclo"),
    })
}

fn homo_cyclo_parent_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
    homo: &[(usize, usize, usize)],
    endpoints: [String; 2],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let homo_name = format!("{}{parent_suffix}", render_c60_homo_operations(homo)?);
    let mut graph = parse_generic_homo_parent(
        &homo_name,
        parent_suffix,
        atom_count,
        parent_bonds,
        parent_label,
    )?
    .graph;
    if graph
        .bonds
        .iter()
        .any(|bond| bond.atoms.contains(&endpoints[0]) && bond.atoms.contains(&endpoints[1]))
    {
        return Err(invalid(
            "P-27.4.4 cyclo endpoints are already bonded".into(),
        ));
    }
    add_single_bond(&mut graph, &endpoints[0], &endpoints[1])?;
    let mut excluded = homo
        .iter()
        .map(|(left, right, offset)| {
            let letter = char::from_u32('a' as u32 + *offset as u32).unwrap();
            format!("homo{left}_{right}_{letter}")
        })
        .collect::<Vec<_>>();
    excluded.extend(endpoints);
    excluded.sort();
    excluded.dedup();
    assign_kekule_matching(&mut graph, &excluded)?;
    for id in &excluded {
        let order = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(id))
            .map(|bond| if bond.kind == BondKind::Double { 2 } else { 1 })
            .sum::<usize>();
        if let Some(atom) = graph.atoms.iter_mut().find(|atom| atom.id == *id) {
            atom.implicit_hydrogens = (4usize.saturating_sub(order)) as u8;
        }
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn name_generic_c60_homo_cyclo(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-27.4.5: undo each candidate new bond, require a canonical homo
    // parent, map both endpoints to cage/compound locants, then reconstruct.
    name_generic_homo_cyclo_parent(graph, 60, C60_BONDS, "(C60-Ih)[5,6]fullerene", "C60")
}

fn name_generic_c70_homo_cyclo(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    name_generic_homo_cyclo_parent(graph, 70, C70_BONDS, "(C70-D5h(6))[5,6]fullerene", "C70")
}

fn name_generic_homo_cyclo_parent(
    graph: &ChemicalGraphV1,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
) -> Result<String, NamingFailure> {
    if graph.atoms.len() <= atom_count {
        return Err(unsupported_modified(format!(
            "P-27.4.5 homo/cyclo requires an expanded {parent_label} cage"
        )));
    }
    let graph_degrees = graph
        .atoms
        .iter()
        .map(|atom| (atom.id.as_str(), graph_neighbors(graph, &atom.id).len()))
        .collect::<HashMap<_, _>>();
    let overfull = graph_degrees
        .iter()
        .filter_map(|(id, degree)| (*degree > 3).then_some(*id))
        .collect::<Vec<_>>();
    let mut candidates = Vec::new();
    for removed in graph.bonds.iter().enumerate().filter_map(|(index, bond)| {
        // P-27.4.4/P-27.4.5: cyclo introduces one single bond. Every cage
        // atom whose degree rose above three must therefore be an endpoint
        // of that same bond. This chemical precondition avoids treating
        // every ordinary cage edge as a possible opening.
        (bond.kind == BondKind::Single
            && overfull
                .iter()
                .all(|id| bond.atoms.iter().any(|endpoint| endpoint == id)))
        .then_some(index)
    }) {
        let endpoint_ids = graph.bonds[removed].atoms.clone();
        let mut opened = graph.clone();
        opened.bonds.remove(removed);
        let degree_two = opened
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 6 && graph_neighbors(&opened, &atom.id).len() == 2)
            .map(|atom| atom.id.clone())
            .collect::<HashSet<_>>();
        for atom in &mut opened.atoms {
            if degree_two.contains(&atom.id) {
                atom.implicit_hydrogens = 2;
            }
        }
        let Ok(homo_name) = name_generic_homo_parent(
            &opened,
            atom_count,
            parent_bonds,
            parent_suffix,
            parent_label,
        ) else {
            continue;
        };
        let homo = parse_rendered_homo_operations_for(&homo_name, parent_suffix)?;
        let canonical = parse_generic_homo_parent(
            &homo_name,
            parent_suffix,
            atom_count,
            parent_bonds,
            parent_label,
        )?;
        let canonical_keys = canonical
            .graph
            .atoms
            .iter()
            .enumerate()
            .filter_map(|(index, atom)| {
                if let Some(locant) = atom.id.strip_prefix('a').and_then(|v| v.parse().ok()) {
                    Some((index, (locant, 0, 0)))
                } else {
                    homo.iter().find_map(|(left, right, offset)| {
                        let letter = char::from_u32('a' as u32 + *offset as u32)?;
                        (atom.id == format!("homo{left}_{right}_{letter}"))
                            .then_some((index, (*left, *right, *offset + 1)))
                    })
                }
            })
            .collect::<HashMap<_, _>>();
        let opened_indices = opened
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (atom.id.as_str(), index))
            .collect::<HashMap<_, _>>();
        for mapping in attributed_topology_assignments(&canonical.graph, &opened)? {
            let mut endpoint_keys = endpoint_ids
                .iter()
                .map(|id| {
                    let actual = opened_indices[id.as_str()];
                    let canonical_index = mapping.iter().position(|mapped| *mapped == actual)?;
                    canonical_keys.get(&canonical_index).copied()
                })
                .collect::<Option<Vec<_>>>()
                .ok_or_else(|| unsupported_modified("cyclo endpoint lacks a homo locant"))?;
            endpoint_keys.sort_unstable();
            if endpoint_keys[0] == endpoint_keys[1] {
                continue;
            }
            // P-27.4.5: every surviving assignment already proves that the
            // removed edge maps to these canonical homo-parent locants.
            // Defer exact reconstruction until after duplicate/symmetry
            // candidates have been ordered, rather than repeating the same
            // large-graph comparison for every cage automorphism.
            candidates.push((homo.clone(), endpoint_keys));
        }
    }
    candidates.sort();
    candidates.dedup();
    let mut selected = None;
    for (homo, endpoints) in candidates {
        let endpoint_graph_ids = endpoints
            .iter()
            .map(|key| render_homo_or_cage_locant(*key))
            .map(|value| {
                value.and_then(|value| {
                    parse_homo_or_cage_locant_for(
                        &value,
                        &homo,
                        atom_count,
                        parent_bonds,
                        parent_label,
                    )
                    .map(|item| item.0)
                })
            })
            .collect::<Result<Vec<_>, _>>()?;
        let rebuilt = homo_cyclo_parent_graph(
            atom_count,
            parent_bonds,
            parent_suffix,
            parent_label,
            &homo,
            [endpoint_graph_ids[0].clone(), endpoint_graph_ids[1].clone()],
        )?;
        if fullerene_graphs_exact_match(&rebuilt, graph)? {
            selected = Some((homo, endpoints));
            break;
        }
    }
    let (homo, endpoints) = selected.ok_or_else(|| {
        unsupported_modified(format!(
            "graph is not an exact P-27.4.5 homo/cyclo {parent_label}"
        ))
    })?;
    let rendered_homo = render_c60_homo_operations(&homo)?;
    let (hydrogen, homo_operation) = rendered_homo.split_once('-').unwrap();
    Ok(format!(
        "{hydrogen}-{},{}-cyclo-{homo_operation}{parent_suffix}",
        render_homo_or_cage_locant(endpoints[0])?,
        render_homo_or_cage_locant(endpoints[1])?
    ))
}

fn name_generic_c60_homo_nor(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-27.4.5: a saturated cage atom exposed by `nor` can have the same
    // local degree/H count as a `homo` methylene. Therefore every nonempty
    // subset of neutral degree-two methylene candidates is tried as inserted
    // paths. Only contraction to an induced C60 fragment followed by exact
    // reconstruction of the supplied graph establishes a valid operation set.
    name_generic_homo_nor_parent(
        graph,
        60,
        C60_BONDS,
        "(C60-Ih)[5,6]fullerene",
        "C60",
        FullerenePinBase::C60,
    )
}

fn name_generic_c70_homo_nor(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    name_generic_homo_nor_parent(
        graph,
        70,
        C70_BONDS,
        "(C70-D5h(6))[5,6]fullerene",
        "C70",
        FullerenePinBase::C70,
    )
}

fn name_generic_homo_nor_parent(
    graph: &ChemicalGraphV1,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<String, NamingFailure> {
    let methylene_candidates = graph
        .atoms
        .iter()
        .filter(|atom| {
            atom.atomic_number == 6
                && atom.formal_charge == 0
                && atom.radical == RadicalState::None
                && atom.implicit_hydrogens == 2
                && graph_neighbors(graph, &atom.id).len() == 2
        })
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    if methylene_candidates.is_empty() {
        return Err(unsupported_modified(
            "P-27.4.5 homo/nor requires an inserted methylene path",
        ));
    }
    let base = fullerene_graph(atom_count, parent_bonds, false)?;
    let mut candidates = Vec::<(Vec<usize>, Vec<(usize, usize, usize)>)>::new();
    fn enumerate_subsets(
        ids: &[String],
        index: usize,
        selected: &mut HashSet<String>,
        visit: &mut dyn FnMut(&HashSet<String>),
    ) {
        if index == ids.len() {
            if !selected.is_empty() {
                visit(selected);
            }
            return;
        }
        enumerate_subsets(ids, index + 1, selected, visit);
        selected.insert(ids[index].clone());
        enumerate_subsets(ids, index + 1, selected, visit);
        selected.remove(&ids[index]);
    }
    enumerate_subsets(
        &methylene_candidates,
        0,
        &mut HashSet::new(),
        &mut |inserted| {
            let attempt = (|| -> Result<(), NamingFailure> {
                let mut pending = inserted.clone();
                let mut paths = Vec::<(String, String, usize)>::new();
                while let Some(start) = pending.iter().next().cloned() {
                    let mut stack = vec![start];
                    let mut component = HashSet::new();
                    while let Some(current) = stack.pop() {
                        if !component.insert(current.clone()) {
                            continue;
                        }
                        for neighbor in graph_neighbors(graph, &current) {
                            if inserted.contains(&neighbor) && !component.contains(&neighbor) {
                                stack.push(neighbor);
                            }
                        }
                    }
                    for id in &component {
                        pending.remove(id);
                    }
                    let mut endpoints = component
                        .iter()
                        .flat_map(|id| graph_neighbors(graph, id))
                        .filter(|neighbor| !component.contains(neighbor))
                        .collect::<Vec<_>>();
                    endpoints.sort();
                    endpoints.dedup();
                    if endpoints.len() != 2 {
                        return Ok(());
                    }
                    paths.push((endpoints[0].clone(), endpoints[1].clone(), component.len()));
                }
                let mut recovered = graph.clone();
                remove_atoms(
                    &mut recovered,
                    &inserted.iter().map(String::as_str).collect::<Vec<_>>(),
                )?;
                for (left, right, _) in &paths {
                    add_single_bond(&mut recovered, left, right)?;
                }
                let recovered_index = recovered
                    .atoms
                    .iter()
                    .enumerate()
                    .map(|(index, atom)| (atom.id.as_str(), index))
                    .collect::<HashMap<_, _>>();
                let recovered_adjacency = graph_adjacency(&recovered);
                let parent_rings = fullerene_five_six_membered_rings(pin_base);
                for mapping in induced_c60_assignments(&recovered, &base)? {
                    if !mapping_meets_fullerene_pin_threshold(
                        &recovered,
                        &mapping,
                        &recovered_adjacency,
                        &parent_rings,
                        pin_base,
                    ) {
                        continue;
                    }
                    let retained = mapping.iter().copied().collect::<HashSet<_>>();
                    let nor = (0..atom_count)
                        .filter(|locant| !retained.contains(locant))
                        .map(|locant| locant + 1)
                        .collect::<Vec<_>>();
                    if nor.is_empty() {
                        continue;
                    }
                    let mut operations = Vec::new();
                    for (left, right, count) in &paths {
                        let mut pair = [
                            mapping[recovered_index[left.as_str()]] + 1,
                            mapping[recovered_index[right.as_str()]] + 1,
                        ];
                        pair.sort_unstable();
                        for offset in 0..*count {
                            operations.push((pair[0], pair[1], offset));
                        }
                    }
                    operations.sort_unstable();
                    if homo_nor_parent_graph(
                        atom_count,
                        parent_bonds,
                        parent_suffix,
                        parent_label,
                        &operations,
                        &nor,
                    )
                    .and_then(|rebuilt| rebuilt.is_isomorphic_to(graph).map_err(invalid))
                    .unwrap_or(false)
                    {
                        candidates.push((nor, operations));
                    }
                }
                Ok(())
            })();
            let _ = attempt;
        },
    );
    candidates.sort();
    candidates.dedup();
    let (nor, operations) = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified(format!(
            "graph is not a recoverable P-27.4.5 homo/nor {parent_label}"
        ))
    })?;
    Ok(format!(
        "{}-{}{parent_suffix}",
        render_c60_homo_operations(&operations)?,
        render_c60_nor_operation(&nor)?
    ))
}

fn parse_homo_compound_locant(value: &str) -> Result<(usize, usize, char), NamingFailure> {
    parse_homo_compound_locant_for(value, C60_BONDS, "C60")
}

fn parse_homo_compound_locant_for(
    value: &str,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
) -> Result<(usize, usize, char), NamingFailure> {
    let letter = value
        .chars()
        .last()
        .filter(|letter| letter.is_ascii_lowercase())
        .ok_or_else(|| invalid("P-27.4.1 homo locant must end in a letter".into()))?;
    let stem = value
        .strip_suffix(letter)
        .expect("last character was taken from the string");
    let (left, right) = stem
        .split_once('(')
        .and_then(|(left, right)| right.strip_suffix(')').map(|right| (left, right)))
        .ok_or_else(|| invalid("P-27.4.1 homo locant must have x(y)a form".into()))?;
    let left = left
        .parse::<usize>()
        .map_err(|error| invalid(error.to_string()))?;
    let right = right
        .parse::<usize>()
        .map_err(|error| invalid(error.to_string()))?;
    if left >= right
        || !parent_bonds
            .iter()
            .any(|(a, b, _)| (*a == left && *b == right) || (*a == right && *b == left))
    {
        return Err(invalid(format!(
            "P-27.4.1 homo locant does not identify a {parent_label} cage bond"
        )));
    }
    Ok((left, right, letter))
}

fn parse_generic_c60_replaced_homo(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    parse_generic_replaced_homo_parent(name, "(C60-Ih)[5,6]fullerene", 60, C60_BONDS, "C60")
}

fn parse_generic_c70_replaced_homo(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    parse_generic_replaced_homo_parent(name, "(C70-D5h(6))[5,6]fullerene", 70, C70_BONDS, "C70")
}

fn parse_generic_replaced_homo_parent(
    name: &str,
    parent_suffix: &str,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.5.2, PDF pp. 283-284: replacement prefixes are cited before the
    // nondetachable homo prefix, although the homo operation has locant
    // priority. Build the homo parent first, then replace its added atoms.
    let stem = name
        .strip_suffix(parent_suffix)
        .ok_or_else(|| unsupported_modified(name))?;
    let (prefix_and_operation, homo_term) = stem
        .rsplit_once('-')
        .filter(|(_, term)| term.ends_with("homo"))
        .ok_or_else(|| unsupported_modified(name))?;
    let (replacement_prefix, operation_locants) = prefix_and_operation
        .rsplit_once('-')
        .ok_or_else(|| unsupported_modified(name))?;
    let operation_count = if homo_term == "homo" {
        1
    } else {
        parse_basic_numerical_term(
            homo_term
                .strip_suffix("homo")
                .ok_or_else(|| unsupported_modified(name))?,
        )
        .map_err(invalid)?
    };
    let operations = operation_locants.split(',').collect::<Vec<_>>();
    if operations.len() != operation_count {
        return Err(invalid(
            "P-27.5.2 homo multiplier does not match operation locants".into(),
        ));
    }
    let base_hydrogen = operations
        .iter()
        .map(|locant| format!("{locant}H"))
        .collect::<Vec<_>>()
        .join(",");
    let base_name = format!("{base_hydrogen}-{operation_locants}-{homo_term}{parent_suffix}");
    let mut parsed = parse_generic_homo_parent(
        &base_name,
        parent_suffix,
        atom_count,
        parent_bonds,
        parent_label,
    )?;
    let mut fields = replacement_prefix.split('-').collect::<Vec<_>>();
    let mut indicated_hydrogen = if fields.first().is_some_and(|field| {
        field
            .split(',')
            .all(|locant| locant.strip_suffix('H').is_some())
    }) {
        fields
            .remove(0)
            .split(',')
            .map(|locant| {
                locant
                    .strip_suffix('H')
                    .expect("checked indicated-H suffix")
                    .to_owned()
            })
            .collect::<Vec<_>>()
    } else {
        Vec::new()
    };
    indicated_hydrogen.sort();
    if fields.is_empty() || fields.len() % 2 != 0 {
        return Err(unsupported_modified(name));
    }
    let mut replacements = Vec::new();
    for pair in fields.chunks_exact(2) {
        let (element, expected) =
            parse_c60_replacement_term(pair[1]).ok_or_else(|| unsupported_modified(name))?;
        for locant in pair[0].split(',') {
            let (simple, bonding) = parse_added_homo_replacement_locant(locant, element)?;
            replacements.push((simple, bonding, element));
        }
        if replacements
            .iter()
            .rev()
            .take_while(|(_, _, candidate)| *candidate == element)
            .count()
            != expected
        {
            return Err(invalid(
                "P-27.5.2 replacement multiplier does not match its locants".into(),
            ));
        }
    }
    let operation_map = operations
        .iter()
        .map(|compound| {
            let (left, right, letter) =
                parse_homo_compound_locant_for(compound, parent_bonds, parent_label)?;
            Ok((
                format!("{left}{letter}"),
                format!("homo{left}_{right}_{letter}"),
            ))
        })
        .collect::<Result<std::collections::HashMap<_, _>, NamingFailure>>()?;
    for (simple, bonding, element) in &replacements {
        // P-27.5.2: replacement may affect either a retained fullerene atom
        // or an atom introduced by `homo`; it is not restricted to replacing
        // every inserted atom.
        let atom_id = if let Some(atom_id) = operation_map.get(simple) {
            atom_id.clone()
        } else {
            let locant = simple
                .parse::<usize>()
                .map_err(|_| invalid(format!("P-27.5.2 invalid replacement locant {simple}")))?;
            if !(1..=atom_count).contains(&locant) {
                return Err(invalid(format!(
                    "P-27.5.2 replacement locant {simple} is outside {parent_label}"
                )));
            }
            format!("a{locant}")
        };
        let atom = parsed
            .graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == atom_id)
            .expect("parsed homo graph contains every retained and inserted locant");
        atom.atomic_number = atomic_number(*element);
        let bond_order_sum = parsed
            .graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom_id))
            .map(|bond| match bond.kind {
                BondKind::Single => 1u8,
                BondKind::Double => 2,
                _ => 0,
            })
            .sum::<u8>();
        atom.implicit_hydrogens = bonding
            .checked_sub(bond_order_sum)
            .ok_or_else(|| invalid("P-27.5.2 bonding number is below its bond order".into()))?;
    }
    // P-27.4.1/P-27.5.2: an unreplaced homo atom keeps the indicated-H
    // descriptor of the carbon homofullerene. A replaced atom contributes
    // indicated H only when its actual bonding number requires it.
    let mut actual_hydrogen = operations
        .iter()
        .map(|compound| {
            let (left, _right, letter) =
                parse_homo_compound_locant_for(compound, parent_bonds, parent_label)?;
            Ok(format!("{left}{letter}"))
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    for (locant, bonding, _element) in &replacements {
        actual_hydrogen.retain(|candidate| candidate != locant);
        let atom_id = operation_map
            .get(locant)
            .cloned()
            .unwrap_or_else(|| format!("a{locant}"));
        let bond_order_sum = parsed
            .graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom_id))
            .map(|bond| match bond.kind {
                BondKind::Single => 1u8,
                BondKind::Double => 2,
                _ => 0,
            })
            .sum::<u8>();
        let hydrogens = bonding.saturating_sub(bond_order_sum);
        if hydrogens == 1 {
            actual_hydrogen.push(locant.clone());
        } else if hydrogens > 1 {
            actual_hydrogen.push(format!("{locant}H{hydrogens}"));
        }
    }
    actual_hydrogen.sort();
    if actual_hydrogen != indicated_hydrogen {
        return Err(invalid(
            "P-27.5.2 indicated hydrogen does not match replacement valence".into(),
        ));
    }
    parsed.graph.validate().map_err(invalid)?;
    let canonical_name = name_generic_replaced_homo_parent(
        &parsed.graph,
        atom_count,
        parent_bonds,
        parent_suffix,
        parent_label,
    )?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.5.2 replacement/homo name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph: parsed.graph,
        canonical_name,
        decisions: modified_decisions(name),
    })
}

fn parse_added_homo_replacement_locant(
    value: &str,
    element: Element,
) -> Result<(String, u8), NamingFailure> {
    let (simple, bonding) = value
        .split_once('λ')
        .map_or((value, None), |(simple, bonding)| (simple, Some(bonding)));
    // P-27.5.2 permits ordinary fullerene locants as well as added-letter
    // locants created by homo operations.
    if let Some(letter) = simple
        .chars()
        .last()
        .filter(|letter| letter.is_ascii_lowercase())
    {
        simple[..simple.len() - letter.len_utf8()]
            .parse::<usize>()
            .map_err(|error| invalid(error.to_string()))?;
    } else {
        simple
            .parse::<usize>()
            .map_err(|error| invalid(error.to_string()))?;
    }
    let bonding = bonding
        .map(str::parse::<u8>)
        .transpose()
        .map_err(|error| invalid(error.to_string()))?
        .unwrap_or_else(|| standard_bonding_number(element));
    Ok((simple.to_owned(), bonding))
}

fn name_generic_c60_replaced_homo(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    name_generic_replaced_homo_parent(graph, 60, C60_BONDS, "(C60-Ih)[5,6]fullerene", "C60")
}

fn name_generic_c70_replaced_homo(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    name_generic_replaced_homo_parent(graph, 70, C70_BONDS, "(C70-D5h(6))[5,6]fullerene", "C70")
}

fn name_generic_replaced_homo_parent(
    graph: &ChemicalGraphV1,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
) -> Result<String, NamingFailure> {
    // P-27.5.2: first minimize the homo compound locants by recovering the
    // carbon homofullerene. Only then compare replacement locants and render
    // replacement prefixes before the structure-modifying prefix.
    if graph.atoms.len() <= atom_count {
        return Err(unsupported_modified(format!(
            "P-27.5.2 replaced homo {parent_label} requires at least one inserted atom"
        )));
    }
    let replacement_indices = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number != 6).then_some(index))
        .collect::<Vec<_>>();
    if replacement_indices.is_empty() {
        return Err(unsupported_modified(
            "P-27.5.2 replacement/homo route requires at least one skeletal replacement",
        ));
    }
    let mut restored = graph.clone();
    for &index in &replacement_indices {
        restored.atoms[index].atomic_number = 6;
        restored.atoms[index].formal_charge = 0;
        restored.atoms[index].radical = RadicalState::None;
        restored.atoms[index].implicit_hydrogens =
            if graph_neighbors(&restored, &restored.atoms[index].id).len() == 2 {
                2
            } else {
                0
            };
    }
    let homo_name = name_generic_homo_parent(
        &restored,
        atom_count,
        parent_bonds,
        parent_suffix,
        parent_label,
    )?;
    let canonical = parse_generic_homo_parent(
        &homo_name,
        parent_suffix,
        atom_count,
        parent_bonds,
        parent_label,
    )?;
    let operation_part = homo_name
        .strip_suffix(parent_suffix)
        .and_then(|stem| stem.rsplit_once('-').map(|(prefix, _)| prefix))
        .and_then(|prefix| prefix.rsplit_once('-').map(|(_, operation)| operation))
        .ok_or_else(|| invalid("P-27.5.2 failed to recover homo operation locants".into()))?;
    let mut canonical_locants = std::collections::HashMap::<usize, String>::new();
    for compound in operation_part.split(',') {
        let (left, right, letter) =
            parse_homo_compound_locant_for(compound, parent_bonds, parent_label)?;
        let id = format!("homo{left}_{right}_{letter}");
        let index = canonical
            .graph
            .atoms
            .iter()
            .position(|atom| atom.id == id)
            .expect("canonical homo graph contains the operation atom");
        canonical_locants.insert(index, format!("{left}{letter}"));
    }
    for locant in 1..=atom_count {
        let index = canonical
            .graph
            .atoms
            .iter()
            .position(|atom| atom.id == format!("a{locant}"))
            .expect("canonical homo graph retains every cage locant");
        canonical_locants.insert(index, locant.to_string());
    }
    // P-27.2.1/P-27.5.2: compare every topology-preserving mapping without
    // allowing parser ids or atom storage order to select replacement
    // locants. The frontier search is exact but avoids factorial enumeration
    // across the nearly uniform fullerene carbon cage.
    let mappings = attributed_topology_assignments(&canonical.graph, &restored)?;
    let mut candidates = Vec::new();
    for mapping in mappings {
        let mut sites = Vec::new();
        for &actual_index in &replacement_indices {
            let canonical_index = mapping
                .iter()
                .position(|mapped| *mapped == actual_index)
                .expect("homo isomorphism contains replacement atom");
            let locant = canonical_locants
                .get(&canonical_index)
                .ok_or_else(|| unsupported_modified("replacement has no canonical P-27 locant"))?
                .clone();
            let atom = &graph.atoms[actual_index];
            let element = element_from_atomic_number(atom.atomic_number).map_err(invalid)?;
            if !C60_REPLACEMENT_ELEMENTS.contains(&element) {
                return Err(unsupported_modified(
                    "P-27.5.2 replacement is outside the shared a-prefix table",
                ));
            }
            let bonding = graph
                .bonds
                .iter()
                .filter(|bond| bond.atoms.contains(&atom.id))
                .map(|bond| match bond.kind {
                    BondKind::Single => Ok(1u8),
                    BondKind::Double => Ok(2),
                    _ => Err(unsupported_modified(
                        "P-27.5.2 replacement requires single/double bonds",
                    )),
                })
                .sum::<Result<u8, _>>()?
                + atom.implicit_hydrogens;
            sites.push((
                heteroatom_seniority(element),
                atomic_number(element),
                locant,
                bonding,
                atom.implicit_hydrogens,
                element,
            ));
        }
        sites.sort_by_key(|(seniority, _, locant, _, _, _)| (*seniority, locant.clone()));
        let mut hydrogen = canonical_locants
            .iter()
            .filter_map(|(canonical_index, locant)| {
                let actual_index = mapping[*canonical_index];
                let atom = &graph.atoms[actual_index];
                let inserted = locant
                    .chars()
                    .last()
                    .is_some_and(|character| character.is_ascii_lowercase());
                if atom.atomic_number == 6 && inserted {
                    Some(format!("{locant}H"))
                } else if atom.atomic_number != 6 && atom.implicit_hydrogens == 1 {
                    Some(format!("{locant}H"))
                } else if atom.atomic_number != 6 && atom.implicit_hydrogens > 1 {
                    Some(format!("{locant}H{}", atom.implicit_hydrogens))
                } else {
                    None
                }
            })
            .collect::<Vec<_>>();
        hydrogen.sort();
        candidates.push((sites, hydrogen));
    }
    candidates.sort_by_key(|(sites, hydrogen)| {
        (
            sites
                .iter()
                .map(|(seniority, atomic_number, locant, bonding, _, _)| {
                    (*seniority, *atomic_number, locant.clone(), *bonding)
                })
                .collect::<Vec<_>>(),
            hydrogen.clone(),
        )
    });
    let (sites, hydrogen) = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified(format!(
            "replacement homofullerene is not {parent_label}-derived"
        ))
    })?;
    let mut fields = Vec::new();
    if !hydrogen.is_empty() {
        fields.push(hydrogen.join(","));
    }
    let mut index = 0;
    while index < sites.len() {
        let end = (index + 1..=sites.len())
            .find(|end| end == &sites.len() || sites[*end].5 != sites[index].5)
            .unwrap_or(sites.len());
        let group = &sites[index..end];
        fields.push(
            group
                .iter()
                .map(|(_, _, locant, bonding, _, element)| {
                    if *bonding == standard_bonding_number(*element) {
                        locant.clone()
                    } else {
                        format!("{locant}λ{bonding}")
                    }
                })
                .collect::<Vec<_>>()
                .join(","),
        );
        let multiplier = if group.len() == 1 {
            String::new()
        } else {
            basic_numerical_term(group.len()).map_err(invalid)?
        };
        fields.push(format!("{multiplier}{}", a_prefix(group[0].5)));
        index = end;
    }
    let operation_suffix = homo_name
        .split_once('-')
        .map(|(_, suffix)| suffix)
        .ok_or_else(|| invalid("P-27.5.2 homo name lacks its operation suffix".into()))?;
    Ok(format!("{}-{operation_suffix}", fields.join("-")))
}

fn attributed_topology_assignments(
    canonical: &ChemicalGraphV1,
    actual: &ChemicalGraphV1,
) -> Result<Vec<Vec<usize>>, NamingFailure> {
    attributed_topology_assignments_with_limit(canonical, actual, None)
}

fn attributed_topology_assignments_with_limit(
    canonical: &ChemicalGraphV1,
    actual: &ChemicalGraphV1,
    limit: Option<usize>,
) -> Result<Vec<Vec<usize>>, NamingFailure> {
    // P-27.2.1: fullerene numbering follows the numbered cage topology. Bond
    // orders from a particular Kekule matching are deliberately not vertex
    // labels, but element, isotope, charge, radical state and implied H are.
    if canonical.atoms.len() != actual.atoms.len() || canonical.bonds.len() != actual.bonds.len() {
        return Ok(Vec::new());
    }
    let left = graph_adjacency(canonical);
    let right = graph_adjacency(actual);
    let candidates = canonical
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| {
            actual
                .atoms
                .iter()
                .enumerate()
                .filter_map(|(other_index, other)| {
                    (left[index].len() == right[other_index].len()
                        && atom.atomic_number == other.atomic_number
                        && atom.isotope == other.isotope
                        && atom.formal_charge == other.formal_charge
                        && atom.radical == other.radical
                        && atom.implicit_hydrogens == other.implicit_hydrogens)
                        .then_some(other_index)
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    if candidates.iter().any(Vec::is_empty) {
        return Ok(Vec::new());
    }
    let mut mapping = vec![None; canonical.atoms.len()];
    let mut used = vec![false; actual.atoms.len()];
    let mut output = Vec::new();
    fn visit(
        left: &[std::collections::HashSet<usize>],
        right: &[std::collections::HashSet<usize>],
        candidates: &[Vec<usize>],
        mapping: &mut [Option<usize>],
        used: &mut [bool],
        output: &mut Vec<Vec<usize>>,
        limit: Option<usize>,
    ) {
        if limit.is_some_and(|limit| output.len() >= limit) {
            return;
        }
        if mapping.iter().all(Option::is_some) {
            output.push(
                mapping
                    .iter()
                    .map(|mapped| mapped.expect("complete P-27 topology assignment"))
                    .collect(),
            );
            return;
        }
        // Prefer the connected mapped frontier. After the first distinctive
        // homo/replacement site this limits each step to cage neighbors,
        // instead of retrying every still-unmapped carbon.
        let node = (0..mapping.len())
            .filter(|node| mapping[*node].is_none())
            .max_by_key(|node| {
                (
                    left[*node]
                        .iter()
                        .filter(|neighbor| mapping[**neighbor].is_some())
                        .count(),
                    usize::MAX - candidates[*node].len(),
                    left[*node].len(),
                )
            })
            .expect("an unmapped P-27 atom exists");
        let frontier = left[node]
            .iter()
            .find_map(|neighbor| mapping[*neighbor])
            .map(|mapped_neighbor| {
                right[mapped_neighbor]
                    .iter()
                    .copied()
                    .filter(|other| candidates[node].contains(other))
                    .collect::<Vec<_>>()
            })
            .unwrap_or_else(|| candidates[node].clone());
        for other in frontier {
            if used[other]
                || mapping
                    .iter()
                    .enumerate()
                    .any(|(mapped_node, mapped_other)| {
                        mapped_other.is_some_and(|mapped_other| {
                            left[node].contains(&mapped_node)
                                != right[other].contains(&mapped_other)
                        })
                    })
            {
                continue;
            }
            let unmapped_left_neighbors = left[node]
                .iter()
                .filter(|neighbor| mapping[**neighbor].is_none())
                .count();
            let available_right_neighbors = right[other]
                .iter()
                .filter(|neighbor| !used[**neighbor])
                .count();
            if unmapped_left_neighbors != available_right_neighbors {
                continue;
            }
            mapping[node] = Some(other);
            used[other] = true;
            visit(left, right, candidates, mapping, used, output, limit);
            used[other] = false;
            mapping[node] = None;
            if limit.is_some_and(|limit| output.len() >= limit) {
                return;
            }
        }
    }
    visit(
        &left,
        &right,
        &candidates,
        &mut mapping,
        &mut used,
        &mut output,
        limit,
    );
    Ok(output)
}

fn fullerene_parent_assignments(
    parent_atoms: usize,
    canonical: &ChemicalGraphV1,
    actual: &ChemicalGraphV1,
) -> Result<Vec<Vec<usize>>, NamingFailure> {
    // P-27.2.1/P-27.4.1: all symmetry-equivalent cage numberings must be
    // compared. Cache the automorphism family of each fixed numbered parent,
    // then find only one id-independent assignment to the caller graph and
    // compose it with that family.
    static C60_AUTOMORPHISMS: std::sync::OnceLock<Vec<Vec<usize>>> = std::sync::OnceLock::new();
    static C70_AUTOMORPHISMS: std::sync::OnceLock<Vec<Vec<usize>>> = std::sync::OnceLock::new();
    // This is a read-only topology invariant, not a naming tie-breaker. It
    // rejects wrong edge openings/contractions before the exact P-27 cage
    // assignment, especially when cyclo joins two homo atoms and no
    // degree-four cage endpoint identifies the added bond.
    if graph_distance_profiles(canonical) != graph_distance_profiles(actual) {
        return Ok(Vec::new());
    }
    let cache = match parent_atoms {
        60 => &C60_AUTOMORPHISMS,
        70 => &C70_AUTOMORPHISMS,
        _ => {
            return Err(unsupported_modified(format!(
                "P-27 parent automorphisms are unavailable for C{parent_atoms}"
            )));
        }
    };
    let automorphisms = cache.get_or_init(|| {
        attributed_topology_assignments(canonical, canonical)
            .expect("fixed P-27 fullerene parent topology is valid")
    });
    let Some(seed) = attributed_topology_assignments_with_limit(canonical, actual, Some(1))?
        .into_iter()
        .next()
    else {
        return Ok(Vec::new());
    };
    Ok(automorphisms
        .iter()
        .map(|automorphism| {
            automorphism
                .iter()
                .map(|canonical_index| seed[*canonical_index])
                .collect()
        })
        .collect())
}

fn graph_distance_profiles(graph: &ChemicalGraphV1) -> Vec<Vec<usize>> {
    let adjacency = graph_adjacency(graph);
    let mut profiles = Vec::with_capacity(adjacency.len());
    for start in 0..adjacency.len() {
        let mut distances = vec![usize::MAX; adjacency.len()];
        distances[start] = 0;
        let mut queue = std::collections::VecDeque::from([start]);
        while let Some(node) = queue.pop_front() {
            for &neighbor in &adjacency[node] {
                if distances[neighbor] == usize::MAX {
                    distances[neighbor] = distances[node] + 1;
                    queue.push_back(neighbor);
                }
            }
        }
        distances.sort_unstable();
        profiles.push(distances);
    }
    profiles.sort();
    profiles
}

fn fullerene_graphs_exact_match(
    canonical: &ChemicalGraphV1,
    actual: &ChemicalGraphV1,
) -> Result<bool, NamingFailure> {
    // P-27 graph operations in this module are ordinary pairwise,
    // nonstereogenic bonds. After topology/atom matching, preserve the
    // reconstructed single/double pattern without invoking the general
    // factorial graph matcher on a 60- or 70-atom cage.
    if canonical
        .bonds
        .iter()
        .chain(&actual.bonds)
        .any(|bond| bond.dative_direction.is_some())
        || !canonical.stereo.is_empty()
        || !actual.stereo.is_empty()
    {
        return canonical.is_isomorphic_to(actual).map_err(invalid);
    }
    let actual_indices = actual
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let actual_bonds = actual
        .bonds
        .iter()
        .map(|bond| {
            let mut endpoints = [
                actual_indices[bond.atoms[0].as_str()],
                actual_indices[bond.atoms[1].as_str()],
            ];
            endpoints.sort_unstable();
            (endpoints, bond.kind)
        })
        .collect::<Vec<_>>();
    let canonical_indices = canonical
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    Ok(attributed_topology_assignments(canonical, actual)?
        .into_iter()
        .any(|mapping| {
            canonical.bonds.iter().all(|bond| {
                let mut endpoints = [
                    mapping[canonical_indices[bond.atoms[0].as_str()]],
                    mapping[canonical_indices[bond.atoms[1].as_str()]],
                ];
                endpoints.sort_unstable();
                actual_bonds.contains(&(endpoints, bond.kind))
            })
        }))
}

fn parse_generic_c60_seco(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.4.3, PDF pp. 281-282: each cited parent bond is cleaved without
    // deleting either endpoint. Multiple bond pairs are colon-separated and
    // use the ordinary multiplicative prefix before `seco`.
    parse_generic_seco_parent(
        name,
        "(C60-Ih)[5,6]fullerene",
        60,
        C60_BONDS,
        "C60",
        FullerenePinBase::C60,
    )
}

fn parse_generic_c70_seco(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.4.3 defines `seco` as a general fullerene structure-modifying
    // operation. The prose does not restrict it to C60; C70 uses the retained
    // parent numbering fixed by P-27.2.1.
    parse_generic_seco_parent(
        name,
        "(C70-D5h(6))[5,6]fullerene",
        70,
        C70_BONDS,
        "C70",
        FullerenePinBase::C70,
    )
}

fn parse_generic_seco_parent(
    name: &str,
    parent_suffix: &str,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<P27FullereneParse, NamingFailure> {
    let body = name
        .strip_suffix(parent_suffix)
        .ok_or_else(|| unsupported_modified(name))?;
    let pairs = parse_seco_operation_for(body, parent_bonds, parent_label)?;
    let graph = seco_parent_graph(atom_count, parent_bonds, &pairs)?;
    let canonical_name = name_generic_seco_parent(
        &graph,
        atom_count,
        parent_bonds,
        parent_suffix,
        parent_label,
        pin_base,
    )?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.4.3 seco name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions("seco"),
    })
}

fn parse_generic_c60_seco_nor(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.4.5, PDF pp. 282-283: citation order is seco before nor, whereas
    // lowest-locant assignment compares nor before seco.
    parse_generic_seco_nor_parent(
        name,
        "(C60-Ih)[5,6]fullerene",
        60,
        C60_BONDS,
        "C60",
        FullerenePinBase::C60,
    )
}

fn parse_generic_c70_seco_nor(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.4.5 orders the operations independently of the selected fullerene
    // parent. C70 uses the same seco-before-nor citation and nor-before-seco
    // lowest-locant comparison on its P-27.2.1 numbering.
    parse_generic_seco_nor_parent(
        name,
        "(C70-D5h(6))[5,6]fullerene",
        70,
        C70_BONDS,
        "C70",
        FullerenePinBase::C70,
    )
}

fn parse_generic_seco_nor_parent(
    name: &str,
    parent_suffix: &str,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<P27FullereneParse, NamingFailure> {
    let body = name
        .strip_suffix(parent_suffix)
        .ok_or_else(|| unsupported_modified(name))?;
    let marker = body
        .find("seco-")
        .ok_or_else(|| unsupported_modified(name))?;
    let seco_end = marker + "seco".len();
    let seco = parse_seco_operation_for(&body[..seco_end], parent_bonds, parent_label)?;
    let nor = parse_nor_operation_for(&body[seco_end + 1..], atom_count, parent_label)?;
    if seco
        .iter()
        .any(|pair| pair.iter().any(|locant| nor.contains(locant)))
    {
        return Err(invalid(
            "P-27.4.5 seco endpoints must survive the preceding nor operation".into(),
        ));
    }
    let graph = seco_nor_parent_graph(atom_count, parent_bonds, &seco, &nor)?;
    let canonical_name = name_generic_seco_nor_parent(
        &graph,
        atom_count,
        parent_bonds,
        parent_suffix,
        parent_label,
        pin_base,
    )?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.4.5 seco/nor name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions("seco-nor"),
    })
}

fn seco_nor_parent_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    seco: &[[usize; 2]],
    nor: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = fullerene_graph(atom_count, parent_bonds, false)?;
    for [left, right] in seco {
        remove_bond(&mut graph, &format!("a{left}"), &format!("a{right}"))?;
    }
    let ids = nor
        .iter()
        .map(|locant| format!("a{locant}"))
        .collect::<Vec<_>>();
    remove_atoms(
        &mut graph,
        &ids.iter().map(String::as_str).collect::<Vec<_>>(),
    )?;
    graph = assign_nor_kekule(graph)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn name_generic_c60_seco_nor(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-27.4.5/P-52.2.6: map the graph as a non-induced C60 subgraph. The
    // complement of mapped atoms is nor; absent parent edges between retained
    // atoms are seco. Candidate order follows assignment priority, not name
    // citation order.
    name_generic_seco_nor_parent(
        graph,
        60,
        C60_BONDS,
        "(C60-Ih)[5,6]fullerene",
        "C60",
        FullerenePinBase::C60,
    )
}

fn name_generic_c70_seco_nor(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    name_generic_seco_nor_parent(
        graph,
        70,
        C70_BONDS,
        "(C70-D5h(6))[5,6]fullerene",
        "C70",
        FullerenePinBase::C70,
    )
}

fn name_generic_seco_nor_parent(
    graph: &ChemicalGraphV1,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<String, NamingFailure> {
    if graph.atoms.is_empty() || graph.atoms.len() >= atom_count {
        return Err(unsupported_modified(format!(
            "P-27.4.5 seco/nor requires a proper nonempty {parent_label} subgraph"
        )));
    }
    let base = fullerene_graph(atom_count, parent_bonds, false)?;
    let mappings = c60_subgraph_assignments(graph, &base, false)?;
    let actual_adjacency = graph_adjacency(graph);
    let parent_rings = fullerene_five_six_membered_rings(pin_base);
    let mut candidates = Vec::new();
    for mapping in mappings {
        if !mapping_meets_fullerene_pin_threshold(
            graph,
            &mapping,
            &actual_adjacency,
            &parent_rings,
            pin_base,
        ) {
            continue;
        }
        let retained = mapping.iter().copied().collect::<HashSet<_>>();
        let nor = (0..atom_count)
            .filter(|locant| !retained.contains(locant))
            .map(|locant| locant + 1)
            .collect::<Vec<_>>();
        let inverse = mapping
            .iter()
            .copied()
            .enumerate()
            .map(|(actual, parent)| (parent, actual))
            .collect::<HashMap<_, _>>();
        let mut seco = parent_bonds
            .iter()
            .filter_map(|(left, right, _)| {
                let left_actual = inverse.get(&(left - 1))?;
                let right_actual = inverse.get(&(right - 1))?;
                (!actual_adjacency[*left_actual].contains(right_actual)).then_some([*left, *right])
            })
            .collect::<Vec<_>>();
        for pair in &mut seco {
            pair.sort_unstable();
        }
        seco.sort_unstable();
        if seco.is_empty() {
            continue;
        }
        candidates.push((nor, seco));
    }
    candidates.sort();
    candidates.dedup();
    candidates.retain(|(nor, seco)| {
        seco_nor_parent_graph(atom_count, parent_bonds, seco, nor)
            .and_then(|candidate| candidate.is_isomorphic_to(graph).map_err(invalid))
            .unwrap_or(false)
    });
    let (nor, seco) = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified(format!(
            "graph is not a recoverable P-27.4.5 seco/nor {parent_label}"
        ))
    })?;
    Ok(format!(
        "{}-{}{parent_suffix}",
        render_c60_seco_operation(&seco)?,
        render_c60_nor_operation(&nor)?
    ))
}

fn name_generic_c60_seco(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-27.4.3/P-27.4.5 and P-52.2.6.3, PDF pp. 282/452: map the spanning
    // subgraph to C60, take every absent parent edge as a seco bond, compare
    // the complete ordered pair list under all cage symmetries, and require
    // at least 11 intact parent rings for the modified-fullerene PIN.
    name_generic_seco_parent(
        graph,
        60,
        C60_BONDS,
        "(C60-Ih)[5,6]fullerene",
        "C60",
        FullerenePinBase::C60,
    )
}

fn name_generic_c70_seco(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-27.4.3/P-52.2.6.3, PDF pp. 282/452: C70 uses the same operation and
    // must retain at least 13 parent rings for the modified-fullerene PIN.
    name_generic_seco_parent(
        graph,
        70,
        C70_BONDS,
        "(C70-D5h(6))[5,6]fullerene",
        "C70",
        FullerenePinBase::C70,
    )
}

fn name_generic_seco_parent(
    graph: &ChemicalGraphV1,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<String, NamingFailure> {
    if graph.atoms.len() != atom_count || graph.bonds.len() >= parent_bonds.len() {
        return Err(unsupported_modified(format!(
            "P-27.4.3 seco {parent_label} requires all {atom_count} atoms and at least one cleaved bond"
        )));
    }
    let base = fullerene_graph(atom_count, parent_bonds, false)?;
    let mappings = spanning_c60_assignments(graph, &base)?;
    let parent_rings = fullerene_five_six_membered_rings(pin_base);
    let actual_adjacency = graph_adjacency(graph);
    let mut candidates = Vec::new();
    for mapping in mappings {
        let mut inverse = vec![0usize; atom_count];
        for (actual, base) in mapping.iter().copied().enumerate() {
            inverse[base] = actual;
        }
        {
            let intact_rings = parent_rings
                .iter()
                .filter(|ring| {
                    ring.iter()
                        .enumerate()
                        .map(|(index, atom)| {
                            ring.iter()
                                .skip(index + 1)
                                .filter(|other| {
                                    actual_adjacency[inverse[*atom]].contains(&inverse[**other])
                                })
                                .count()
                        })
                        .sum::<usize>()
                        == ring.len()
                })
                .count();
            if !p52_2_6_modified_fullerene_name_is_pin(
                pin_base.preferred_base(),
                graph.atoms.len(),
                intact_rings,
            ) {
                continue;
            }
        }
        let mut pairs = parent_bonds
            .iter()
            .filter_map(|(left, right, _)| {
                (!actual_adjacency[inverse[left - 1]].contains(&inverse[right - 1]))
                    .then_some([*left, *right])
            })
            .collect::<Vec<_>>();
        pairs.iter_mut().for_each(|pair| pair.sort_unstable());
        pairs.sort_unstable();
        candidates.push(pairs);
    }
    candidates.sort();
    candidates.dedup();
    candidates.retain(|pairs| {
        seco_parent_graph(atom_count, parent_bonds, pairs)
            .and_then(|candidate| candidate.is_isomorphic_to(graph).map_err(invalid))
            .unwrap_or(false)
    });
    let pairs = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified(format!(
            "graph has no PIN-eligible P-27.4.3 seco {parent_label} mapping"
        ))
    })?;
    Ok(format!(
        "{}{parent_suffix}",
        render_c60_seco_operation(&pairs)?
    ))
}

fn seco_parent_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    pairs: &[[usize; 2]],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = fullerene_graph(atom_count, parent_bonds, false)?;
    for [left, right] in pairs {
        remove_bond(&mut graph, &format!("a{left}"), &format!("a{right}"))?;
    }
    assign_kekule_matching(&mut graph, &[])?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn parse_seco_operation_for(
    body: &str,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
) -> Result<Vec<[usize; 2]>, NamingFailure> {
    let (locants, operation) = body
        .rsplit_once('-')
        .ok_or_else(|| unsupported_modified(body))?;
    let expected = if operation == "seco" {
        1
    } else {
        let multiplier = operation
            .strip_suffix("seco")
            .ok_or_else(|| unsupported_modified(body))?;
        let count = parse_basic_numerical_term(multiplier).map_err(invalid)?;
        if count < 2 {
            return Err(invalid(
                "P-27.4.3 uses bare `seco` for one cleaved bond".into(),
            ));
        }
        count
    };
    let pairs = locants
        .split(':')
        .map(|pair| {
            parse_fullerene_bond_locants_for(pair, "P-27.4.3 seco", parent_bonds, parent_label)
                .map(|(left, right)| [left, right])
        })
        .collect::<Result<Vec<_>, _>>()?;
    if pairs.len() != expected
        || pairs.windows(2).any(|pair| pair[0] >= pair[1])
        || pairs.iter().collect::<std::collections::HashSet<_>>().len() != pairs.len()
    {
        return Err(invalid(
            "P-27.4.3 seco pairs must be distinct, ordered, and match the multiplier".into(),
        ));
    }
    Ok(pairs)
}

fn render_c60_seco_operation(pairs: &[[usize; 2]]) -> Result<String, NamingFailure> {
    let operation = if pairs.len() == 1 {
        "seco".to_owned()
    } else {
        format!(
            "{}seco",
            basic_numerical_term(pairs.len()).map_err(invalid)?
        )
    };
    Ok(format!(
        "{}-{operation}",
        pairs
            .iter()
            .map(|pair| format!("{},{}", pair[0], pair[1]))
            .collect::<Vec<_>>()
            .join(":")
    ))
}

fn parse_fullerene_bond_locants_for(
    value: &str,
    context: &str,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
) -> Result<(usize, usize), NamingFailure> {
    let atom_count = parent_bonds
        .iter()
        .flat_map(|(left, right, _)| [*left, *right])
        .max()
        .ok_or_else(|| invalid(format!("{context} parent bond table is empty")))?;
    let (left, right) = parse_two_fullerene_locants(value, context, atom_count, parent_label)?;
    if !parent_bonds
        .iter()
        .any(|(a, b, _)| (*a == left && *b == right) || (*a == right && *b == left))
    {
        return Err(invalid(format!(
            "{context} locants do not identify a {parent_label} cage bond"
        )));
    }
    Ok((left, right))
}

fn parse_two_fullerene_locants(
    value: &str,
    context: &str,
    atom_count: usize,
    parent_label: &str,
) -> Result<(usize, usize), NamingFailure> {
    let (left, right) = value
        .split_once(',')
        .ok_or_else(|| invalid(format!("{context} requires two locants")))?;
    let left = left
        .parse::<usize>()
        .map_err(|error| invalid(error.to_string()))?;
    let right = right
        .parse::<usize>()
        .map_err(|error| invalid(error.to_string()))?;
    if left >= right || !(1..=atom_count).contains(&left) || !(1..=atom_count).contains(&right) {
        return Err(invalid(format!(
            "{context} requires two distinct ascending {parent_label} locants"
        )));
    }
    Ok((left, right))
}

fn parse_generic_c60_nor(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.4.2, PDF p. 281: `nor` deletes the cited carbon and does not
    // reconnect any incident bond. Ordinary multiplicative prefixes express
    // every deletion count above one; the rule deliberately sets no numeric
    // upper limit and distinguishes blocks from isolated deleted atoms.
    parse_generic_nor_parent(
        name,
        "(C60-Ih)[5,6]fullerene",
        60,
        C60_BONDS,
        "C60",
        FullerenePinBase::C60,
    )
}

fn parse_generic_c70_nor(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.4.2 uses the retained systematic numbering of the chosen fullerene
    // parent; P-27.2.1 supplies that fixed numbering for C70-D5h(6).
    parse_generic_nor_parent(
        name,
        "(C70-D5h(6))[5,6]fullerene",
        70,
        C70_BONDS,
        "C70",
        FullerenePinBase::C70,
    )
}

fn parse_generic_nor_parent(
    name: &str,
    parent_suffix: &str,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<P27FullereneParse, NamingFailure> {
    let body = name
        .strip_suffix(parent_suffix)
        .ok_or_else(|| unsupported_modified(name))?;
    let locants = parse_nor_operation_for(body, atom_count, parent_label)?;
    let mut graph = fullerene_graph(atom_count, parent_bonds, false)?;
    let ids = locants
        .iter()
        .map(|locant| format!("a{locant}"))
        .collect::<Vec<_>>();
    remove_atoms(
        &mut graph,
        &ids.iter().map(String::as_str).collect::<Vec<_>>(),
    )?;
    graph = assign_nor_kekule(graph)?;
    let canonical_name = name_generic_nor_parent(
        &graph,
        atom_count,
        parent_bonds,
        parent_suffix,
        parent_label,
        pin_base,
    )?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.4.2 nor name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions("nor"),
    })
}

fn parse_nor_operation_for(
    body: &str,
    atom_count: usize,
    parent_label: &str,
) -> Result<Vec<usize>, NamingFailure> {
    let (locants, operation) = body
        .rsplit_once('-')
        .ok_or_else(|| unsupported_modified(body))?;
    let expected_count = if operation == "nor" {
        1
    } else {
        let multiplier = operation
            .strip_suffix("nor")
            .ok_or_else(|| unsupported_modified(body))?;
        let count = parse_basic_numerical_term(multiplier).map_err(invalid)?;
        if count < 2 {
            return Err(invalid(
                "P-27.4.2 uses bare `nor` for a single deletion".into(),
            ));
        }
        count
    };
    let locants = locants
        .split(',')
        .map(|value| {
            value
                .parse::<usize>()
                .map_err(|error| invalid(error.to_string()))
        })
        .collect::<Result<Vec<_>, _>>()?;
    if locants.len() != expected_count
        || locants.windows(2).any(|pair| pair[0] >= pair[1])
        || locants
            .iter()
            .any(|locant| !(1..=atom_count).contains(locant))
        || locants.len() >= atom_count
    {
        return Err(invalid(format!(
            "P-27.4.2 requires the stated number of distinct ascending {parent_label} locants"
        )));
    }
    Ok(locants)
}

fn render_c60_nor_operation(locants: &[usize]) -> Result<String, NamingFailure> {
    let operation = if locants.len() == 1 {
        "nor".to_owned()
    } else {
        format!(
            "{}nor",
            basic_numerical_term(locants.len()).map_err(invalid)?
        )
    };
    Ok(format!(
        "{}-{operation}",
        locants
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(",")
    ))
}

fn parse_generic_c60_cyclo_nor(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.4.4-.5, PDF pp. 282-283: `cyclo` creates a bond in an already
    // modified cage and is cited before `nor`, although `nor` controls the
    // first lowest-locant comparison. The indicated-H locant identifies the
    // saturated endpoint produced by the new bond.
    parse_generic_cyclo_nor_parent(
        name,
        "(C60-Ih)[5,6]fullerene",
        60,
        C60_BONDS,
        "C60",
        FullerenePinBase::C60,
    )
}

fn parse_generic_c70_cyclo_nor(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.4.4-.5 defines cyclo on an already modified fullerene parent.
    // The citation/assignment priority is unchanged for numbered C70.
    parse_generic_cyclo_nor_parent(
        name,
        "(C70-D5h(6))[5,6]fullerene",
        70,
        C70_BONDS,
        "C70",
        FullerenePinBase::C70,
    )
}

fn parse_generic_cyclo_nor_parent(
    name: &str,
    parent_suffix: &str,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<P27FullereneParse, NamingFailure> {
    let body = name
        .strip_suffix(parent_suffix)
        .ok_or_else(|| unsupported_modified(name))?;
    let marker = body
        .find("cyclo-")
        .ok_or_else(|| unsupported_modified(name))?;
    let cyclo_end = marker + "cyclo".len();
    let (hydrogen, cyclo_operation) = body[..cyclo_end]
        .split_once('-')
        .ok_or_else(|| invalid("P-27.4.5 cyclo/nor name lacks indicated H".into()))?;
    let hydrogen = hydrogen
        .split(',')
        .map(|value| {
            value
                .strip_suffix('H')
                .ok_or_else(|| invalid("P-27.4.5 cyclo/nor name lacks indicated H".into()))?
                .parse::<usize>()
                .map_err(|error| invalid(error.to_string()))
        })
        .collect::<Result<Vec<_>, _>>()?;
    if hydrogen.is_empty()
        || hydrogen.windows(2).any(|pair| pair[0] >= pair[1])
        || hydrogen
            .iter()
            .any(|locant| !(1..=atom_count).contains(locant))
    {
        return Err(invalid(
            "P-27.4.5 indicated-H locants must be distinct and ascending".into(),
        ));
    }
    let cyclo = parse_cyclo_operation_for(cyclo_operation, atom_count, parent_label)?;
    if hydrogen.iter().any(|locant| {
        !cyclo
            .iter()
            .any(|pair| pair[0] == *locant || pair[1] == *locant)
    }) {
        return Err(invalid(
            "P-27.4.5 indicated-H locant must be a cyclo endpoint".into(),
        ));
    }
    let deleted = parse_nor_operation_for(&body[cyclo_end + 1..], atom_count, parent_label)?;
    if cyclo
        .iter()
        .flatten()
        .any(|locant| deleted.contains(locant))
    {
        return Err(invalid(
            "P-27.4.5 cyclo endpoint cannot also be deleted by nor".into(),
        ));
    }
    let graph = cyclo_nor_parent_graph(atom_count, parent_bonds, &hydrogen, &cyclo, &deleted)?;
    let canonical_name = name_generic_cyclo_nor_parent(
        &graph,
        atom_count,
        parent_bonds,
        parent_suffix,
        parent_label,
        pin_base,
    )?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.4.5 cyclo/nor name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions("cyclo-nor"),
    })
}

fn parse_cyclo_operation_for(
    body: &str,
    atom_count: usize,
    parent_label: &str,
) -> Result<Vec<[usize; 2]>, NamingFailure> {
    let (locants, operation) = body
        .rsplit_once('-')
        .ok_or_else(|| unsupported_modified(body))?;
    let expected = if operation == "cyclo" {
        1
    } else {
        let multiplier = operation
            .strip_suffix("cyclo")
            .ok_or_else(|| unsupported_modified(body))?;
        let count = parse_basic_numerical_term(multiplier).map_err(invalid)?;
        if count < 2 {
            return Err(invalid(
                "P-27.4.4 uses bare `cyclo` for one newly formed bond".into(),
            ));
        }
        count
    };
    let pairs = locants
        .split(':')
        .map(|pair| {
            parse_two_fullerene_locants(pair, "P-27.4.4 cyclo", atom_count, parent_label)
                .map(|(left, right)| [left, right])
        })
        .collect::<Result<Vec<_>, _>>()?;
    if pairs.len() != expected
        || pairs.windows(2).any(|pair| pair[0] >= pair[1])
        || pairs.iter().collect::<HashSet<_>>().len() != pairs.len()
    {
        return Err(invalid(
            "P-27.4.4 cyclo pairs must be distinct, ordered, and match the multiplier".into(),
        ));
    }
    Ok(pairs)
}

fn render_cyclo_operation(pairs: &[[usize; 2]]) -> Result<String, NamingFailure> {
    let operation = if pairs.len() == 1 {
        "cyclo".to_owned()
    } else {
        format!(
            "{}cyclo",
            basic_numerical_term(pairs.len()).map_err(invalid)?
        )
    };
    Ok(format!(
        "{}-{operation}",
        pairs
            .iter()
            .map(|pair| format!("{},{}", pair[0], pair[1]))
            .collect::<Vec<_>>()
            .join(":")
    ))
}

type HomoLocantKey = (usize, usize, usize);

fn parse_homo_cyclo_operation_for(
    body: &str,
    homo: &[(usize, usize, usize)],
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
) -> Result<Vec<([String; 2], [HomoLocantKey; 2])>, NamingFailure> {
    // P-27.4.5, PDF p. 282: homo is assigned before cyclo, so a cyclo
    // endpoint may use a compound locant created by an earlier homo
    // insertion. Multiplicative cyclo still uses colon-separated bond pairs.
    let (locants, operation) = body
        .rsplit_once('-')
        .ok_or_else(|| unsupported_modified(body))?;
    let expected = if operation == "cyclo" {
        1
    } else {
        let count = parse_basic_numerical_term(
            operation
                .strip_suffix("cyclo")
                .ok_or_else(|| unsupported_modified(body))?,
        )
        .map_err(invalid)?;
        if count < 2 {
            return Err(invalid(
                "P-27.4.4 uses bare `cyclo` for one newly formed bond".into(),
            ));
        }
        count
    };
    let mut pairs = locants
        .split(':')
        .map(|pair| {
            let values = pair
                .split(',')
                .map(|value| {
                    parse_homo_or_cage_locant_for(
                        value,
                        homo,
                        atom_count,
                        parent_bonds,
                        parent_label,
                    )
                })
                .collect::<Result<Vec<_>, _>>()?;
            if values.len() != 2 || values[0].1 >= values[1].1 {
                return Err(invalid(
                    "P-27.4.4 cyclo requires two distinct ascending locants".into(),
                ));
            }
            Ok((
                [values[0].0.clone(), values[1].0.clone()],
                [values[0].1, values[1].1],
            ))
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    if pairs.len() != expected {
        return Err(invalid(
            "P-27.4.4 cyclo pair count must match its multiplier".into(),
        ));
    }
    pairs.sort_by_key(|pair| pair.1);
    if pairs.windows(2).any(|pair| pair[0].1 >= pair[1].1) {
        return Err(invalid(
            "P-27.4.4 cyclo pairs must be distinct and ascending".into(),
        ));
    }
    Ok(pairs)
}

fn render_homo_cyclo_operation(pairs: &[[HomoLocantKey; 2]]) -> Result<String, NamingFailure> {
    let operation = if pairs.len() == 1 {
        "cyclo".to_owned()
    } else {
        format!(
            "{}cyclo",
            basic_numerical_term(pairs.len()).map_err(invalid)?
        )
    };
    Ok(format!(
        "{}-{operation}",
        pairs
            .iter()
            .map(|pair| {
                Ok(format!(
                    "{},{}",
                    render_homo_or_cage_locant(pair[0])?,
                    render_homo_or_cage_locant(pair[1])?
                ))
            })
            .collect::<Result<Vec<_>, NamingFailure>>()?
            .join(":")
    ))
}

fn homo_cyclo_seco_nor_parent_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
    hydrogen: &[String],
    cyclo: &[[String; 2]],
    seco: &[[usize; 2]],
    homo: &[(usize, usize, usize)],
    nor: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-27.4.5, PDF pp. 282-283: apply the source's assignment order
    // nor, homo, seco, cyclo to one attributed graph. The implementation
    // constructs homo first only because its compound-locant atoms must
    // physically exist before the remaining graph edits can reference them.
    let homo_name = format!("{}{parent_suffix}", render_c60_homo_operations(homo)?);
    let mut graph = parse_generic_homo_parent(
        &homo_name,
        parent_suffix,
        atom_count,
        parent_bonds,
        parent_label,
    )?
    .graph;
    for [left, right] in seco {
        if nor.contains(left) || nor.contains(right) {
            return Err(invalid("P-27.4.5 seco endpoints must survive nor".into()));
        }
        remove_bond(&mut graph, &format!("a{left}"), &format!("a{right}"))?;
    }
    let deleted = nor
        .iter()
        .map(|locant| format!("a{locant}"))
        .collect::<Vec<_>>();
    remove_atoms(
        &mut graph,
        &deleted.iter().map(String::as_str).collect::<Vec<_>>(),
    )?;
    for endpoints in cyclo {
        if endpoints.iter().any(|endpoint| deleted.contains(endpoint)) {
            return Err(invalid("P-27.4.5 cyclo endpoints must survive nor".into()));
        }
        if graph
            .bonds
            .iter()
            .any(|bond| bond.atoms.contains(&endpoints[0]) && bond.atoms.contains(&endpoints[1]))
        {
            return Err(invalid(
                "P-27.4.4 cyclo endpoints are already bonded".into(),
            ));
        }
        add_single_bond(&mut graph, &endpoints[0], &endpoints[1])?;
    }
    let mut excluded = homo
        .iter()
        .map(|(left, right, offset)| {
            let letter =
                char::from_u32('a' as u32 + *offset as u32).expect("validated homo locant offset");
            format!("homo{left}_{right}_{letter}")
        })
        .collect::<Vec<_>>();
    // P-27.4.4: every endpoint of a newly formed bond is outside the
    // residual Kekule matching. A tetracoordinate endpoint carries no
    // indicated H, so matching exclusions and printed H locants are not
    // interchangeable sets.
    excluded.extend(cyclo.iter().flatten().cloned());
    excluded.extend(hydrogen.iter().cloned());
    excluded.sort();
    excluded.dedup();
    assign_kekule_matching(&mut graph, &excluded)?;
    for id in &excluded {
        let order = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(id))
            .map(|bond| if bond.kind == BondKind::Double { 2 } else { 1 })
            .sum::<usize>();
        if let Some(atom) = graph.atoms.iter_mut().find(|atom| atom.id == *id) {
            atom.implicit_hydrogens = (4usize.saturating_sub(order)) as u8;
        }
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn parse_generic_c60_homo_cyclo_seco_nor(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    parse_generic_homo_cyclo_seco_nor_parent(
        name,
        "(C60-Ih)[5,6]fullerene",
        60,
        C60_BONDS,
        "C60",
        FullerenePinBase::C60,
    )
}

fn parse_generic_c60_replaced_homo_cyclo_seco_nor(
    name: &str,
) -> Result<P27FullereneParse, NamingFailure> {
    parse_generic_replaced_homo_cyclo_seco_nor_parent(
        name,
        "(C60-Ih)[5,6]fullerene",
        60,
        C60_BONDS,
        "C60",
        FullerenePinBase::C60,
    )
}

fn parse_generic_c70_replaced_homo_cyclo_seco_nor(
    name: &str,
) -> Result<P27FullereneParse, NamingFailure> {
    parse_generic_replaced_homo_cyclo_seco_nor_parent(
        name,
        "(C70-D5h(6))[5,6]fullerene",
        70,
        C70_BONDS,
        "C70",
        FullerenePinBase::C70,
    )
}

fn fullerene_modified_locant_for_id(id: &str) -> Option<String> {
    if let Some(locant) = id.strip_prefix('a') {
        locant.parse::<usize>().ok()?;
        return Some(locant.into());
    }
    let fields = id.strip_prefix("homo")?.split('_').collect::<Vec<_>>();
    if fields.len() != 3 {
        return None;
    }
    fields[0].parse::<usize>().ok()?;
    fields[1].parse::<usize>().ok()?;
    let letter = fields[2].chars().next()?;
    (letter.is_ascii_lowercase() && fields[2].len() == 1)
        .then(|| format!("{}{}", fields[0], letter))
}

fn replaced_modified_atom_id(
    graph: &ChemicalGraphV1,
    locant: &str,
) -> Result<String, NamingFailure> {
    graph
        .atoms
        .iter()
        .find_map(|atom| {
            (fullerene_modified_locant_for_id(&atom.id).as_deref() == Some(locant))
                .then(|| atom.id.clone())
        })
        .ok_or_else(|| invalid(format!("P-27.5.2 replacement locant {locant} is absent")))
}

fn parse_generic_replaced_homo_cyclo_seco_nor_parent(
    name: &str,
    parent_suffix: &str,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.4.5/P-27.5.2, PDF pp. 282-284: replacement prefixes are
    // detachable from the cited operation string, but they do not displace
    // the reverse operation-priority tuple used to choose fullerene locants.
    let stem = name
        .strip_suffix(parent_suffix)
        .ok_or_else(|| unsupported_modified(name))?;
    let cyclo_word = stem
        .find("cyclo-")
        .ok_or_else(|| unsupported_modified(name))?;
    let before_cyclo = stem[..cyclo_word].trim_end_matches('-');
    let operation_start = before_cyclo
        .rfind('-')
        .map(|index| index + 1)
        .ok_or_else(|| unsupported_modified(name))?;
    let prefix = stem[..operation_start].trim_end_matches('-');
    let operation_suffix = &stem[operation_start..];
    let mut fields = prefix.split('-').collect::<Vec<_>>();
    let hydrogen = fields
        .first()
        .filter(|field| {
            field
                .split(',')
                .all(|locant| locant.ends_with('H') || locant.contains('H'))
        })
        .copied()
        .ok_or_else(|| invalid("P-27.5.2 combined name lacks indicated hydrogen".into()))?;
    fields.remove(0);
    if fields.is_empty() || fields.len() % 2 != 0 {
        return Err(unsupported_modified(
            "P-27.5.2 combined name lacks locant/replacement-prefix pairs",
        ));
    }
    let base_name = format!("{hydrogen}-{operation_suffix}{parent_suffix}");
    let mut parsed = parse_generic_homo_cyclo_seco_nor_parent(
        &base_name,
        parent_suffix,
        atom_count,
        parent_bonds,
        parent_label,
        pin_base,
    )?;
    for pair in fields.chunks_exact(2) {
        let (element, expected) =
            parse_c60_replacement_term(pair[1]).ok_or_else(|| unsupported_modified(name))?;
        let locants = pair[0].split(',').collect::<Vec<_>>();
        if locants.len() != expected {
            return Err(invalid(
                "P-27.5.2 replacement multiplier does not match its locants".into(),
            ));
        }
        for locant in locants {
            let (simple, bonding) = parse_added_homo_replacement_locant(locant, element)?;
            let atom_id = replaced_modified_atom_id(&parsed.graph, &simple)?;
            let bond_order_sum = parsed
                .graph
                .bonds
                .iter()
                .filter(|bond| bond.atoms.contains(&atom_id))
                .map(|bond| match bond.kind {
                    BondKind::Single => Ok(1u8),
                    BondKind::Double => Ok(2),
                    _ => Err(unsupported_modified(
                        "P-27.5.2 replacement requires single/double bonds",
                    )),
                })
                .sum::<Result<u8, _>>()?;
            let atom = parsed
                .graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == atom_id)
                .expect("located replacement atom remains in graph");
            atom.atomic_number = atomic_number(element);
            atom.formal_charge = 0;
            atom.radical = RadicalState::None;
            atom.implicit_hydrogens = bonding
                .checked_sub(bond_order_sum)
                .ok_or_else(|| invalid("P-27.5.2 bonding number is below its bond order".into()))?;
        }
    }
    parsed.graph.validate().map_err(invalid)?;
    let canonical_name = name_generic_replaced_homo_cyclo_seco_nor_parent(
        &parsed.graph,
        atom_count,
        parent_bonds,
        parent_suffix,
        parent_label,
        pin_base,
    )?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.5.2 combined replacement name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph: parsed.graph,
        canonical_name,
        decisions: modified_decisions("replacement-homo-cyclo-seco-nor"),
    })
}

fn parse_generic_c70_homo_cyclo_seco_nor(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    parse_generic_homo_cyclo_seco_nor_parent(
        name,
        "(C70-D5h(6))[5,6]fullerene",
        70,
        C70_BONDS,
        "C70",
        FullerenePinBase::C70,
    )
}

fn parse_generic_homo_cyclo_seco_nor_parent(
    name: &str,
    parent_suffix: &str,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<P27FullereneParse, NamingFailure> {
    let body = name
        .strip_suffix(parent_suffix)
        .ok_or_else(|| unsupported_modified(name))?;
    let (hydrogen_text, operations) = body
        .split_once('-')
        .ok_or_else(|| unsupported_modified(name))?;
    let cyclo_end = operations
        .find("cyclo-")
        .map(|index| index + "cyclo".len())
        .ok_or_else(|| unsupported_modified(name))?;
    let after_cyclo = &operations[cyclo_end + 1..];
    let seco_end = after_cyclo
        .find("seco-")
        .map(|index| index + "seco".len())
        .ok_or_else(|| unsupported_modified(name))?;
    let after_seco = &after_cyclo[seco_end + 1..];
    let homo_end = after_seco
        .find("homo-")
        .map(|index| index + "homo".len())
        .ok_or_else(|| unsupported_modified(name))?;
    let homo_operation = &after_seco[..homo_end];
    let homo_locants = homo_operation
        .rsplit_once('-')
        .map(|(locants, _)| locants)
        .ok_or_else(|| unsupported_modified(name))?;
    let homo_hydrogen = homo_locants
        .split(',')
        .map(|locant| format!("{locant}H"))
        .collect::<Vec<_>>()
        .join(",");
    let homo_name = format!("{homo_hydrogen}-{homo_operation}{parent_suffix}");
    let homo = parse_rendered_homo_operations_for(&homo_name, parent_suffix)?;
    let cyclo = parse_homo_cyclo_operation_for(
        &operations[..cyclo_end],
        &homo,
        atom_count,
        parent_bonds,
        parent_label,
    )?;
    let seco = parse_seco_operation_for(&after_cyclo[..seco_end], parent_bonds, parent_label)?;
    let nor = parse_nor_operation_for(&after_seco[homo_end + 1..], atom_count, parent_label)?;
    let mut hydrogen = hydrogen_text
        .split(',')
        .map(|value| {
            let locant = value
                .strip_suffix('H')
                .ok_or_else(|| invalid("P-27.4.5 combined name lacks indicated H".into()))?;
            parse_homo_or_cage_locant_for(locant, &homo, atom_count, parent_bonds, parent_label)
        })
        .collect::<Result<Vec<_>, _>>()?;
    hydrogen.sort_by_key(|item| item.1);
    if hydrogen.windows(2).any(|pair| pair[0].1 >= pair[1].1) {
        return Err(invalid(
            "P-27.4.5 indicated-H locants must be distinct and ascending".into(),
        ));
    }
    let cyclo_ids = cyclo.iter().map(|pair| pair.0.clone()).collect::<Vec<_>>();
    let hydrogen_ids = hydrogen
        .iter()
        .map(|item| item.0.clone())
        .collect::<Vec<_>>();
    let graph = homo_cyclo_seco_nor_parent_graph(
        atom_count,
        parent_bonds,
        parent_suffix,
        parent_label,
        &hydrogen_ids,
        &cyclo_ids,
        &seco,
        &homo,
        &nor,
    )?;
    let canonical_name = name_generic_homo_cyclo_seco_nor_parent(
        &graph,
        atom_count,
        parent_bonds,
        parent_suffix,
        parent_label,
        pin_base,
    )?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.4.5 four-operation name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions("homo-cyclo-seco-nor"),
    })
}

fn name_generic_c60_homo_cyclo_seco_nor(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    name_generic_homo_cyclo_seco_nor_parent(
        graph,
        60,
        C60_BONDS,
        "(C60-Ih)[5,6]fullerene",
        "C60",
        FullerenePinBase::C60,
    )
}

fn name_generic_c70_homo_cyclo_seco_nor(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    name_generic_homo_cyclo_seco_nor_parent(
        graph,
        70,
        C70_BONDS,
        "(C70-D5h(6))[5,6]fullerene",
        "C70",
        FullerenePinBase::C70,
    )
}

fn name_generic_c60_replaced_homo_cyclo_seco_nor(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    name_generic_replaced_homo_cyclo_seco_nor_parent(
        graph,
        60,
        C60_BONDS,
        "(C60-Ih)[5,6]fullerene",
        "C60",
        FullerenePinBase::C60,
    )
}

fn name_generic_c70_replaced_homo_cyclo_seco_nor(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    name_generic_replaced_homo_cyclo_seco_nor_parent(
        graph,
        70,
        C70_BONDS,
        "(C70-D5h(6))[5,6]fullerene",
        "C70",
        FullerenePinBase::C70,
    )
}

fn name_generic_replaced_homo_cyclo_seco_nor_parent(
    graph: &ChemicalGraphV1,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<String, NamingFailure> {
    let replacement_indices = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number != 6).then_some(index))
        .collect::<Vec<_>>();
    if replacement_indices.is_empty() {
        return Err(unsupported_modified(
            "P-27.5.2 combined route requires skeletal replacement",
        ));
    }
    let mut restored = graph.clone();
    for &index in &replacement_indices {
        let atom_id = restored.atoms[index].id.clone();
        let bond_order_sum = restored
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom_id))
            .map(|bond| match bond.kind {
                BondKind::Single => Ok(1u8),
                BondKind::Double => Ok(2),
                _ => Err(unsupported_modified(
                    "P-27.5.2 replacement requires single/double bonds",
                )),
            })
            .sum::<Result<u8, _>>()?;
        restored.atoms[index].atomic_number = 6;
        restored.atoms[index].formal_charge = 0;
        restored.atoms[index].radical = RadicalState::None;
        restored.atoms[index].implicit_hydrogens = 4u8.saturating_sub(bond_order_sum);
    }
    let base_name = name_generic_homo_cyclo_seco_nor_parent(
        &restored,
        atom_count,
        parent_bonds,
        parent_suffix,
        parent_label,
        pin_base,
    )?;
    let canonical = parse_generic_homo_cyclo_seco_nor_parent(
        &base_name,
        parent_suffix,
        atom_count,
        parent_bonds,
        parent_label,
        pin_base,
    )?;
    let mappings = attributed_topology_assignments(&canonical.graph, &restored)?;
    let mut candidates = Vec::new();
    for mapping in mappings {
        let mut sites = Vec::new();
        for &actual_index in &replacement_indices {
            let canonical_index = mapping
                .iter()
                .position(|mapped| *mapped == actual_index)
                .expect("topology mapping contains replacement atom");
            let locant =
                fullerene_modified_locant_for_id(&canonical.graph.atoms[canonical_index].id)
                    .ok_or_else(|| {
                        unsupported_modified(
                            "replacement has no canonical modified-fullerene locant",
                        )
                    })?;
            let atom = &graph.atoms[actual_index];
            let element = element_from_atomic_number(atom.atomic_number).map_err(invalid)?;
            if !C60_REPLACEMENT_ELEMENTS.contains(&element) {
                return Err(unsupported_modified(
                    "P-27.5.2 replacement is outside the shared a-prefix table",
                ));
            }
            let bond_order_sum = graph
                .bonds
                .iter()
                .filter(|bond| bond.atoms.contains(&atom.id))
                .map(|bond| match bond.kind {
                    BondKind::Single => Ok(1u8),
                    BondKind::Double => Ok(2),
                    _ => Err(unsupported_modified(
                        "P-27.5.2 replacement requires single/double bonds",
                    )),
                })
                .sum::<Result<u8, _>>()?;
            sites.push((
                heteroatom_seniority(element),
                atomic_number(element),
                locant,
                bond_order_sum + atom.implicit_hydrogens,
                element,
            ));
        }
        sites.sort_by_key(|(seniority, _, locant, _, _)| (*seniority, locant.clone()));
        candidates.push(sites);
    }
    candidates.sort_by_key(|sites| {
        sites
            .iter()
            .map(|(seniority, atomic_number, locant, bonding, _)| {
                (*seniority, *atomic_number, locant.clone(), *bonding)
            })
            .collect::<Vec<_>>()
    });
    let sites = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified(format!(
            "replacement modified fullerene is not {parent_label}-derived"
        ))
    })?;
    let mut replacement_fields = Vec::new();
    let mut index = 0;
    while index < sites.len() {
        let end = (index + 1..=sites.len())
            .find(|end| end == &sites.len() || sites[*end].4 != sites[index].4)
            .unwrap_or(sites.len());
        let group = &sites[index..end];
        replacement_fields.push(
            group
                .iter()
                .map(|(_, _, locant, bonding, element)| {
                    if *bonding == standard_bonding_number(*element) {
                        locant.clone()
                    } else {
                        format!("{locant}λ{bonding}")
                    }
                })
                .collect::<Vec<_>>()
                .join(","),
        );
        let multiplier = if group.len() == 1 {
            String::new()
        } else {
            basic_numerical_term(group.len()).map_err(invalid)?
        };
        replacement_fields.push(format!("{multiplier}{}", a_prefix(group[0].4)));
        index = end;
    }
    let (hydrogen, operation_suffix) = base_name
        .strip_suffix(parent_suffix)
        .and_then(|stem| stem.split_once('-'))
        .ok_or_else(|| invalid("P-27.4.5 combined name lacks indicated hydrogen".into()))?;
    Ok(format!(
        "{hydrogen}-{}-{operation_suffix}{parent_suffix}",
        replacement_fields.join("-")
    ))
}

fn enumerate_nonempty_id_subsets(
    ids: &[String],
    index: usize,
    selected: &mut HashSet<String>,
    visit: &mut dyn FnMut(&HashSet<String>),
) {
    if index == ids.len() {
        if !selected.is_empty() {
            visit(selected);
        }
        return;
    }
    enumerate_nonempty_id_subsets(ids, index + 1, selected, visit);
    selected.insert(ids[index].clone());
    enumerate_nonempty_id_subsets(ids, index + 1, selected, visit);
    selected.remove(&ids[index]);
}

fn selected_homo_paths(
    graph: &ChemicalGraphV1,
    inserted: &HashSet<String>,
) -> Result<Vec<(String, Vec<String>, String)>, NamingFailure> {
    let mut pending = inserted.clone();
    let mut paths = Vec::new();
    while let Some(start) = pending.iter().next().cloned() {
        let mut stack = vec![start];
        let mut component = HashSet::new();
        while let Some(current) = stack.pop() {
            if !component.insert(current.clone()) {
                continue;
            }
            for neighbor in graph_neighbors(graph, &current) {
                if inserted.contains(&neighbor) && !component.contains(&neighbor) {
                    stack.push(neighbor);
                }
            }
        }
        for id in &component {
            pending.remove(id);
        }
        let mut endpoints = component
            .iter()
            .flat_map(|id| graph_neighbors(graph, id))
            .filter(|neighbor| !component.contains(neighbor))
            .collect::<Vec<_>>();
        endpoints.sort();
        endpoints.dedup();
        if endpoints.len() != 2 {
            return Err(unsupported_modified(
                "P-27.4.5 homo insertion must be an unbranched path between two retained atoms",
            ));
        }
        let mut ordered = Vec::new();
        let mut previous = endpoints[0].clone();
        let mut current = graph_neighbors(graph, &previous)
            .into_iter()
            .find(|neighbor| component.contains(neighbor))
            .ok_or_else(|| unsupported_modified("homo path lacks its first inserted atom"))?;
        loop {
            ordered.push(current.clone());
            let next = graph_neighbors(graph, &current)
                .into_iter()
                .find(|neighbor| component.contains(neighbor) && *neighbor != previous);
            let Some(next) = next else {
                break;
            };
            previous = current;
            current = next;
        }
        if ordered.len() != component.len()
            || !graph_neighbors(graph, ordered.last().expect("nonempty path"))
                .contains(&endpoints[1])
        {
            return Err(unsupported_modified(
                "P-27.4.5 selected homo atoms do not form one simple path",
            ));
        }
        paths.push((endpoints[0].clone(), ordered, endpoints[1].clone()));
    }
    Ok(paths)
}

fn homo_key_graph_id(key: HomoLocantKey) -> Result<String, NamingFailure> {
    if key.1 == 0 {
        Ok(format!("a{}", key.0))
    } else {
        let letter = char::from_u32('a' as u32 + (key.2 - 1) as u32)
            .ok_or_else(|| invalid("P-27.4.5 homo compound locant exceeds z".into()))?;
        Ok(format!("homo{}_{}_{}", key.0, key.1, letter))
    }
}

fn name_generic_homo_cyclo_seco_nor_parent(
    graph: &ChemicalGraphV1,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<String, NamingFailure> {
    // P-27.4.5, PDF pp. 282-283: decompose all four structure-modifying
    // operations in assignment order. Candidate comparison is nor, homo,
    // seco, cyclo; only the final renderer reverses those classes.
    if graph.atoms.len() <= atom_count.saturating_sub(2) {
        return Err(unsupported_modified(format!(
            "P-27.4.5 four-operation {parent_label} requires retained and inserted atoms"
        )));
    }
    let indicated = graph
        .atoms
        .iter()
        .filter(|atom| {
            atom.atomic_number == 6
                && atom.implicit_hydrogens == 1
                && graph_neighbors(graph, &atom.id).len() == 3
                && graph
                    .bonds
                    .iter()
                    .filter(|bond| bond.atoms.contains(&atom.id))
                    .all(|bond| bond.kind == BondKind::Single)
        })
        .map(|atom| atom.id.clone())
        .collect::<HashSet<_>>();
    if indicated.is_empty() {
        return Err(unsupported_modified(
            "P-27.4.5 four-operation graph lacks an indicated-H cyclo endpoint",
        ));
    }
    let candidate_bonds = graph
        .bonds
        .iter()
        .enumerate()
        .filter_map(|(index, bond)| {
            bond.atoms
                .iter()
                .any(|atom| indicated.contains(atom))
                .then_some(index)
        })
        .collect::<Vec<_>>();
    let subset_count = 1usize
        .checked_shl(candidate_bonds.len() as u32)
        .ok_or_else(|| unsupported_modified("too many four-operation cyclo candidates"))?;
    let base = fullerene_graph(atom_count, parent_bonds, false)?;
    let parent_rings = fullerene_five_six_membered_rings(pin_base);
    let mut candidates = Vec::<(
        Vec<usize>,
        Vec<(usize, usize, usize)>,
        Vec<[usize; 2]>,
        Vec<[HomoLocantKey; 2]>,
        Vec<HomoLocantKey>,
    )>::new();
    for mask in 1..subset_count {
        let removed = candidate_bonds
            .iter()
            .enumerate()
            .filter_map(|(bit, bond)| ((mask >> bit) & 1 == 1).then_some(*bond))
            .collect::<Vec<_>>();
        if removed.len() > indicated.len()
            || indicated.iter().any(|atom| {
                !removed
                    .iter()
                    .any(|bond| graph.bonds[*bond].atoms.contains(atom))
            })
        {
            continue;
        }
        let removed_endpoints = removed
            .iter()
            .map(|bond| graph.bonds[*bond].atoms.clone())
            .collect::<Vec<_>>();
        let mut opened = graph.clone();
        let mut descending = removed;
        descending.sort_unstable_by(|left, right| right.cmp(left));
        for bond in descending {
            opened.bonds.remove(bond);
        }
        let degree_two = opened
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 6 && graph_neighbors(&opened, &atom.id).len() == 2)
            .map(|atom| atom.id.clone())
            .collect::<HashSet<_>>();
        for atom in &mut opened.atoms {
            if degree_two.contains(&atom.id) {
                atom.implicit_hydrogens = 2;
            }
        }
        let methylene_candidates = opened
            .atoms
            .iter()
            .filter(|atom| {
                atom.atomic_number == 6
                    && atom.formal_charge == 0
                    && atom.radical == RadicalState::None
                    && atom.implicit_hydrogens == 2
                    && graph_neighbors(&opened, &atom.id).len() == 2
            })
            .map(|atom| atom.id.clone())
            .collect::<Vec<_>>();
        enumerate_nonempty_id_subsets(
            &methylene_candidates,
            0,
            &mut HashSet::new(),
            &mut |inserted| {
                let attempt = (|| -> Result<(), NamingFailure> {
                    let paths = selected_homo_paths(&opened, inserted)?;
                    let mut recovered = opened.clone();
                    remove_atoms(
                        &mut recovered,
                        &inserted.iter().map(String::as_str).collect::<Vec<_>>(),
                    )?;
                    for (left, _, right) in &paths {
                        if recovered
                            .bonds
                            .iter()
                            .any(|bond| bond.atoms.contains(left) && bond.atoms.contains(right))
                        {
                            return Ok(());
                        }
                        add_single_bond(&mut recovered, left, right)?;
                    }
                    let recovered_adjacency = graph_adjacency(&recovered);
                    let recovered_index = recovered
                        .atoms
                        .iter()
                        .enumerate()
                        .map(|(index, atom)| (atom.id.as_str(), index))
                        .collect::<HashMap<_, _>>();
                    for mapping in c60_subgraph_assignments(&recovered, &base, false)? {
                        if !mapping_meets_fullerene_pin_threshold(
                            &recovered,
                            &mapping,
                            &recovered_adjacency,
                            &parent_rings,
                            pin_base,
                        ) {
                            continue;
                        }
                        let retained = mapping.iter().copied().collect::<HashSet<_>>();
                        let nor = (0..atom_count)
                            .filter(|parent| !retained.contains(parent))
                            .map(|parent| parent + 1)
                            .collect::<Vec<_>>();
                        if nor.is_empty() {
                            continue;
                        }
                        let inverse = mapping
                            .iter()
                            .copied()
                            .enumerate()
                            .map(|(actual, parent)| (parent, actual))
                            .collect::<HashMap<_, _>>();
                        let mut seco = parent_bonds
                            .iter()
                            .filter_map(|(left, right, _)| {
                                let left_actual = inverse.get(&(left - 1))?;
                                let right_actual = inverse.get(&(right - 1))?;
                                (!recovered_adjacency[*left_actual].contains(right_actual))
                                    .then_some([*left, *right])
                            })
                            .collect::<Vec<_>>();
                        seco.iter_mut().for_each(|pair| pair.sort_unstable());
                        seco.sort_unstable();
                        if seco.is_empty() {
                            continue;
                        }
                        let mut homo = Vec::new();
                        let mut inserted_keys = HashMap::<String, HomoLocantKey>::new();
                        for (first, ordered, last) in &paths {
                            let first_parent = mapping[recovered_index[first.as_str()]] + 1;
                            let last_parent = mapping[recovered_index[last.as_str()]] + 1;
                            let (left, right, sequence) = if first_parent < last_parent {
                                (first_parent, last_parent, ordered.clone())
                            } else {
                                let mut reversed = ordered.clone();
                                reversed.reverse();
                                (last_parent, first_parent, reversed)
                            };
                            for (offset, id) in sequence.into_iter().enumerate() {
                                homo.push((left, right, offset));
                                inserted_keys.insert(id, (left, right, offset + 1));
                            }
                        }
                        homo.sort_unstable();
                        let mut cyclo = removed_endpoints
                            .iter()
                            .map(|endpoints| {
                                let mut keys = endpoints
                                    .iter()
                                    .map(|id| {
                                        if let Some(key) = inserted_keys.get(id) {
                                            return Ok(*key);
                                        }
                                        let actual =
                                            *recovered_index.get(id.as_str()).ok_or_else(|| {
                                                unsupported_modified(
                                                    "cyclo endpoint vanished during homo contraction",
                                                )
                                            })?;
                                        Ok((mapping[actual] + 1, 0, 0))
                                    })
                                    .collect::<Result<Vec<_>, NamingFailure>>()?;
                                keys.sort_unstable();
                                Ok([keys[0], keys[1]])
                            })
                            .collect::<Result<Vec<_>, NamingFailure>>()?;
                        cyclo.sort_unstable();
                        let mut hydrogen = inserted_keys.values().copied().collect::<Vec<_>>();
                        for endpoints in &removed_endpoints {
                            for id in endpoints {
                                if graph
                                    .atoms
                                    .iter()
                                    .any(|atom| atom.id == *id && atom.implicit_hydrogens > 0)
                                {
                                    let key = if let Some(key) = inserted_keys.get(id) {
                                        *key
                                    } else {
                                        let actual = recovered_index[id.as_str()];
                                        (mapping[actual] + 1, 0, 0)
                                    };
                                    hydrogen.push(key);
                                }
                            }
                        }
                        hydrogen.sort_unstable();
                        hydrogen.dedup();
                        let hydrogen_ids = hydrogen
                            .iter()
                            .copied()
                            .map(homo_key_graph_id)
                            .collect::<Result<Vec<_>, _>>()?;
                        let cyclo_ids = cyclo
                            .iter()
                            .map(|pair| {
                                Ok([homo_key_graph_id(pair[0])?, homo_key_graph_id(pair[1])?])
                            })
                            .collect::<Result<Vec<_>, NamingFailure>>()?;
                        let reconstructed = homo_cyclo_seco_nor_parent_graph(
                            atom_count,
                            parent_bonds,
                            parent_suffix,
                            parent_label,
                            &hydrogen_ids,
                            &cyclo_ids,
                            &seco,
                            &homo,
                            &nor,
                        )
                        .and_then(|rebuilt| rebuilt.is_isomorphic_to(graph).map_err(invalid))
                        .unwrap_or(false);
                        if reconstructed {
                            candidates.push((nor, homo, seco, cyclo, hydrogen));
                        }
                    }
                    Ok(())
                })();
                let _ = attempt;
            },
        );
    }
    candidates.sort();
    candidates.dedup();
    let (nor, homo, seco, cyclo, hydrogen) = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified(format!(
            "graph is not a recoverable P-27.4.5 four-operation {parent_label}"
        ))
    })?;
    let rendered_homo = render_c60_homo_operations(&homo)?;
    let (_, homo_operation) = rendered_homo
        .split_once('-')
        .expect("rendered homo contains indicated-H delimiter");
    Ok(format!(
        "{}-{}-{}-{homo_operation}-{}{parent_suffix}",
        hydrogen
            .iter()
            .map(|key| Ok(format!("{}H", render_homo_or_cage_locant(*key)?)))
            .collect::<Result<Vec<_>, NamingFailure>>()?
            .join(","),
        render_homo_cyclo_operation(&cyclo)?,
        render_c60_seco_operation(&seco)?,
        render_c60_nor_operation(&nor)?
    ))
}

fn cyclo_nor_parent_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    hydrogen: &[usize],
    cyclo: &[[usize; 2]],
    deleted: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    cyclo_seco_nor_parent_graph(atom_count, parent_bonds, hydrogen, cyclo, &[], deleted)
}

fn cyclo_seco_nor_parent_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    hydrogen: &[usize],
    cyclo: &[[usize; 2]],
    seco: &[[usize; 2]],
    deleted: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = fullerene_graph(atom_count, parent_bonds, false)?;
    for [left, right] in seco {
        if deleted.contains(left) || deleted.contains(right) {
            return Err(invalid(
                "P-27.4.5 seco endpoints must survive the preceding nor operation".into(),
            ));
        }
        remove_bond(&mut graph, &format!("a{left}"), &format!("a{right}"))?;
    }
    let deleted_ids = deleted
        .iter()
        .map(|locant| format!("a{locant}"))
        .collect::<Vec<_>>();
    remove_atoms(
        &mut graph,
        &deleted_ids.iter().map(String::as_str).collect::<Vec<_>>(),
    )?;
    for [left, right] in cyclo {
        if graph.bonds.iter().any(|bond| {
            bond.atoms.contains(&format!("a{left}")) && bond.atoms.contains(&format!("a{right}"))
        }) {
            return Err(invalid(
                "P-27.4.4 cyclo endpoints are already bonded in the modified cage".into(),
            ));
        }
        add_single_bond(&mut graph, &format!("a{left}"), &format!("a{right}"))?;
    }
    let excluded = hydrogen
        .iter()
        .map(|locant| format!("a{locant}"))
        .collect::<Vec<_>>();
    assign_kekule_matching(&mut graph, &excluded)?;
    for id in &excluded {
        let bond_order_sum = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(id))
            .map(|bond| if bond.kind == BondKind::Double { 2 } else { 1 })
            .sum::<usize>();
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *id)
            .expect("indicated-H cyclo endpoint survives nor")
            .implicit_hydrogens = (4usize.saturating_sub(bond_order_sum)) as u8;
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn parse_generic_c60_cyclo_seco_nor(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    parse_generic_cyclo_seco_nor_parent(
        name,
        "(C60-Ih)[5,6]fullerene",
        60,
        C60_BONDS,
        "C60",
        FullerenePinBase::C60,
    )
}

fn parse_generic_c70_cyclo_seco_nor(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    parse_generic_cyclo_seco_nor_parent(
        name,
        "(C70-D5h(6))[5,6]fullerene",
        70,
        C70_BONDS,
        "C70",
        FullerenePinBase::C70,
    )
}

fn parse_generic_cyclo_seco_nor_parent(
    name: &str,
    parent_suffix: &str,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.4.5, PDF p. 282: citation is cyclo, seco, nor, while assignment
    // compares the same operation classes in the reverse order.
    let body = name
        .strip_suffix(parent_suffix)
        .ok_or_else(|| unsupported_modified(name))?;
    let cyclo_marker = body
        .find("cyclo-")
        .ok_or_else(|| unsupported_modified(name))?;
    let cyclo_end = cyclo_marker + "cyclo".len();
    let (hydrogen, cyclo_operation) = body[..cyclo_end]
        .split_once('-')
        .ok_or_else(|| unsupported_modified(name))?;
    let hydrogen = hydrogen
        .split(',')
        .map(|value| {
            value
                .strip_suffix('H')
                .ok_or_else(|| invalid("P-27.4.5 cyclo name lacks indicated H".into()))?
                .parse::<usize>()
                .map_err(|error| invalid(error.to_string()))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let cyclo = parse_cyclo_operation_for(cyclo_operation, atom_count, parent_label)?;
    let remainder = &body[cyclo_end + 1..];
    let seco_marker = remainder
        .find("seco-")
        .ok_or_else(|| unsupported_modified(name))?;
    let seco_end = seco_marker + "seco".len();
    let seco = parse_seco_operation_for(&remainder[..seco_end], parent_bonds, parent_label)?;
    let nor = parse_nor_operation_for(&remainder[seco_end + 1..], atom_count, parent_label)?;
    if hydrogen.is_empty()
        || hydrogen.windows(2).any(|pair| pair[0] >= pair[1])
        || hydrogen.iter().any(|locant| {
            !cyclo
                .iter()
                .any(|pair| pair[0] == *locant || pair[1] == *locant)
        })
        || cyclo
            .iter()
            .flatten()
            .chain(seco.iter().flatten())
            .any(|locant| nor.contains(locant))
    {
        return Err(invalid(
            "P-27.4.5 cyclo/seco endpoints and indicated-H locants must survive nor".into(),
        ));
    }
    let graph =
        cyclo_seco_nor_parent_graph(atom_count, parent_bonds, &hydrogen, &cyclo, &seco, &nor)?;
    let canonical_name = name_generic_cyclo_seco_nor_parent(
        &graph,
        atom_count,
        parent_bonds,
        parent_suffix,
        parent_label,
        pin_base,
    )?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.4.5 cyclo/seco/nor name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions("cyclo-seco-nor"),
    })
}

fn name_generic_c60_cyclo_seco_nor(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    name_generic_cyclo_seco_nor_parent(
        graph,
        60,
        C60_BONDS,
        "(C60-Ih)[5,6]fullerene",
        "C60",
        FullerenePinBase::C60,
    )
}

fn name_generic_c70_cyclo_seco_nor(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    name_generic_cyclo_seco_nor_parent(
        graph,
        70,
        C70_BONDS,
        "(C70-D5h(6))[5,6]fullerene",
        "C70",
        FullerenePinBase::C70,
    )
}

fn name_generic_cyclo_seco_nor_parent(
    graph: &ChemicalGraphV1,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<String, NamingFailure> {
    if graph.atoms.is_empty() || graph.atoms.len() >= atom_count {
        return Err(unsupported_modified(format!(
            "P-27.4.5 cyclo/seco/nor requires a proper {parent_label} fragment"
        )));
    }
    let indicated = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            let incident = graph
                .bonds
                .iter()
                .filter(|bond| bond.atoms.contains(&atom.id))
                .collect::<Vec<_>>();
            (atom.atomic_number == 6
                && atom.implicit_hydrogens == 1
                && incident.len() == 3
                && incident.iter().all(|bond| bond.kind == BondKind::Single))
            .then_some(index)
        })
        .collect::<Vec<_>>();
    if indicated.is_empty() {
        return Err(unsupported_modified(
            "P-27.4.5 cyclo/seco/nor requires indicated-H cyclo endpoints",
        ));
    }
    let base = fullerene_graph(atom_count, parent_bonds, false)?;
    let atom_indices = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let candidate_bonds = graph
        .bonds
        .iter()
        .enumerate()
        .filter_map(|(index, bond)| {
            indicated
                .iter()
                .any(|atom| bond.atoms.contains(&graph.atoms[*atom].id))
                .then_some(index)
        })
        .collect::<Vec<_>>();
    let parent_rings = fullerene_five_six_membered_rings(pin_base);
    let subset_count = 1usize
        .checked_shl(candidate_bonds.len() as u32)
        .ok_or_else(|| unsupported_modified("too many cyclo/seco/nor bond candidates"))?;
    let mut candidates = Vec::new();
    for mask in 1..subset_count {
        let removed = candidate_bonds
            .iter()
            .enumerate()
            .filter_map(|(bit, bond)| ((mask >> bit) & 1 == 1).then_some(*bond))
            .collect::<Vec<_>>();
        if removed.len() > indicated.len()
            || indicated.iter().any(|atom| {
                !removed
                    .iter()
                    .any(|bond| graph.bonds[*bond].atoms.contains(&graph.atoms[*atom].id))
            })
        {
            continue;
        }
        let removed_endpoints = removed
            .iter()
            .map(|bond| {
                graph.bonds[*bond]
                    .atoms
                    .iter()
                    .map(|id| atom_indices[id.as_str()])
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let mut opened = graph.clone();
        let mut descending = removed;
        descending.sort_unstable_by(|left, right| right.cmp(left));
        for bond in descending {
            opened.bonds.remove(bond);
        }
        let opened_adjacency = graph_adjacency(&opened);
        for mapping in c60_subgraph_assignments(&opened, &base, false)? {
            if !mapping_meets_fullerene_pin_threshold(
                &opened,
                &mapping,
                &opened_adjacency,
                &parent_rings,
                pin_base,
            ) {
                continue;
            }
            let retained = mapping.iter().copied().collect::<HashSet<_>>();
            let nor = (0..atom_count)
                .filter(|parent| !retained.contains(parent))
                .map(|parent| parent + 1)
                .collect::<Vec<_>>();
            let inverse = mapping
                .iter()
                .copied()
                .enumerate()
                .map(|(actual, parent)| (parent, actual))
                .collect::<HashMap<_, _>>();
            let mut seco = parent_bonds
                .iter()
                .filter_map(|(left, right, _)| {
                    let left_actual = inverse.get(&(left - 1))?;
                    let right_actual = inverse.get(&(right - 1))?;
                    (!opened_adjacency[*left_actual].contains(right_actual))
                        .then_some([*left, *right])
                })
                .collect::<Vec<_>>();
            seco.iter_mut().for_each(|pair| pair.sort_unstable());
            seco.sort_unstable();
            if seco.is_empty() {
                continue;
            }
            let mut cyclo = removed_endpoints
                .iter()
                .map(|pair| {
                    let mut mapped = [mapping[pair[0]] + 1, mapping[pair[1]] + 1];
                    mapped.sort_unstable();
                    mapped
                })
                .collect::<Vec<_>>();
            cyclo.sort_unstable();
            let mut hydrogen = indicated
                .iter()
                .map(|atom| mapping[*atom] + 1)
                .collect::<Vec<_>>();
            hydrogen.sort_unstable();
            if cyclo_seco_nor_parent_graph(atom_count, parent_bonds, &hydrogen, &cyclo, &seco, &nor)
                .and_then(|rebuilt| rebuilt.is_isomorphic_to(graph).map_err(invalid))
                .unwrap_or(false)
            {
                candidates.push((nor, seco, cyclo, hydrogen));
            }
        }
    }
    candidates.sort();
    candidates.dedup();
    let (nor, seco, cyclo, hydrogen) = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified(format!(
            "graph is not a recoverable P-27.4.5 cyclo/seco/nor {parent_label}"
        ))
    })?;
    Ok(format!(
        "{}-{}-{}-{}{parent_suffix}",
        hydrogen
            .iter()
            .map(|locant| format!("{locant}H"))
            .collect::<Vec<_>>()
            .join(","),
        render_cyclo_operation(&cyclo)?,
        render_c60_seco_operation(&seco)?,
        render_c60_nor_operation(&nor)?
    ))
}

fn name_generic_c60_cyclo_nor(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-27.4.4-.5, PDF pp. 282-283: the indicated-H carbon is the only cage
    // atom excluded from the rearranged double-bond matching. Removing each
    // of its incident single bonds in turn reveals which candidate restores
    // an induced C60 nor subgraph. Candidate keys compare nor locants first,
    // then the cyclo locant set, matching the source's reverse assignment
    // priority; rendering reverses citation order to cyclo before nor.
    name_generic_cyclo_nor_parent(
        graph,
        60,
        C60_BONDS,
        "(C60-Ih)[5,6]fullerene",
        "C60",
        FullerenePinBase::C60,
    )
}

fn name_generic_c70_cyclo_nor(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    name_generic_cyclo_nor_parent(
        graph,
        70,
        C70_BONDS,
        "(C70-D5h(6))[5,6]fullerene",
        "C70",
        FullerenePinBase::C70,
    )
}

fn name_generic_cyclo_nor_parent(
    graph: &ChemicalGraphV1,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<String, NamingFailure> {
    if graph.atoms.is_empty() || graph.atoms.len() >= atom_count {
        return Err(unsupported_modified(format!(
            "P-27.4.5 cyclo/nor requires a proper retained {parent_label} fragment"
        )));
    }
    let indicated = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            let incident = graph
                .bonds
                .iter()
                .filter(|bond| bond.atoms.contains(&atom.id))
                .collect::<Vec<_>>();
            (atom.atomic_number == 6
                && atom.implicit_hydrogens == 1
                && incident.len() == 3
                && incident.iter().all(|bond| bond.kind == BondKind::Single))
            .then_some(index)
        })
        .collect::<Vec<_>>();
    if indicated.is_empty() {
        return Err(unsupported_modified(
            "P-27.4.5 cyclo/nor requires indicated-H tricoordinate carbon endpoints",
        ));
    }
    let base = fullerene_graph(atom_count, parent_bonds, false)?;
    let candidate_bonds = graph
        .bonds
        .iter()
        .enumerate()
        .filter_map(|(index, bond)| {
            indicated
                .iter()
                .any(|atom| bond.atoms.contains(&graph.atoms[*atom].id))
                .then_some(index)
        })
        .collect::<Vec<_>>();
    let atom_indices = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<std::collections::HashMap<_, _>>();
    let parent_rings = fullerene_five_six_membered_rings(pin_base);
    let mut candidates = Vec::new();
    let subset_count = 1usize
        .checked_shl(candidate_bonds.len() as u32)
        .ok_or_else(|| unsupported_modified("too many P-27.4.4 cyclo bond candidates"))?;
    for mask in 1..subset_count {
        let removed_bonds = candidate_bonds
            .iter()
            .enumerate()
            .filter_map(|(bit, bond)| ((mask >> bit) & 1 == 1).then_some(*bond))
            .collect::<Vec<_>>();
        // Each newly formed cyclo bond contributes at least one saturated
        // indicated-H endpoint in this carbon cyclo/nor route. More removed
        // bonds than indicated sites cannot reconstruct the attributed graph
        // and only create expensive false induced-subgraph searches.
        if removed_bonds.len() > indicated.len() {
            continue;
        }
        if indicated.iter().any(|atom| {
            !removed_bonds
                .iter()
                .any(|bond| graph.bonds[*bond].atoms.contains(&graph.atoms[*atom].id))
        }) {
            continue;
        }
        let endpoints = removed_bonds
            .iter()
            .map(|bond| {
                graph.bonds[*bond]
                    .atoms
                    .iter()
                    .map(|id| atom_indices[id.as_str()])
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let mut opened = graph.clone();
        let mut descending = removed_bonds.clone();
        descending.sort_unstable_by(|left, right| right.cmp(left));
        for removed in descending {
            opened.bonds.remove(removed);
        }
        for mapping in induced_c60_assignments(&opened, &base)? {
            let opened_adjacency = graph_adjacency(&opened);
            if !mapping_meets_fullerene_pin_threshold(
                &opened,
                &mapping,
                &opened_adjacency,
                &parent_rings,
                pin_base,
            ) {
                continue;
            }
            let retained = mapping
                .iter()
                .copied()
                .collect::<std::collections::HashSet<_>>();
            let deleted = (0..atom_count)
                .filter(|index| !retained.contains(index))
                .map(|index| index + 1)
                .collect::<Vec<_>>();
            let mut cyclo = endpoints
                .iter()
                .map(|pair| {
                    let mut mapped = [mapping[pair[0]] + 1, mapping[pair[1]] + 1];
                    mapped.sort_unstable();
                    mapped
                })
                .collect::<Vec<_>>();
            cyclo.sort_unstable();
            let mut hydrogen = indicated
                .iter()
                .map(|atom| mapping[*atom] + 1)
                .collect::<Vec<_>>();
            hydrogen.sort_unstable();
            if cyclo_nor_parent_graph(atom_count, parent_bonds, &hydrogen, &cyclo, &deleted)
                .and_then(|rebuilt| rebuilt.is_isomorphic_to(graph).map_err(invalid))
                .unwrap_or(false)
            {
                candidates.push((deleted, cyclo, hydrogen));
            }
        }
    }
    candidates.sort();
    candidates.dedup();
    let (deleted, cyclo, hydrogen) = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified(format!(
            "P-27.4.5 graph cannot be recovered as cyclo/nor {parent_label}"
        ))
    })?;
    Ok(format!(
        "{}-{}-{}{parent_suffix}",
        hydrogen
            .iter()
            .map(|locant| format!("{locant}H"))
            .collect::<Vec<_>>()
            .join(","),
        render_cyclo_operation(&cyclo)?,
        render_c60_nor_operation(&deleted)?
    ))
}

fn assign_nor_kekule(graph: ChemicalGraphV1) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-27.4.2: an odd number of remaining carbon atoms cannot itself carry
    // a perfect matching. Try each possible saturated carbon in parent-locant
    // order; an even carbon count needs no such exclusion.
    let exclusions = if graph.atoms.len() % 2 == 0 {
        vec![Vec::new()]
    } else {
        graph
            .atoms
            .iter()
            .map(|atom| vec![atom.id.clone()])
            .collect::<Vec<_>>()
    };
    for excluded in exclusions {
        let mut candidate = graph.clone();
        if assign_kekule_matching(&mut candidate, &excluded).is_err() {
            continue;
        }
        for id in &excluded {
            let degree = candidate
                .bonds
                .iter()
                .filter(|bond| bond.atoms.contains(id))
                .count();
            if let Some(atom) = candidate.atoms.iter_mut().find(|atom| atom.id == *id) {
                atom.implicit_hydrogens = (4usize.saturating_sub(degree)) as u8;
            }
        }
        candidate.components[0].atoms =
            candidate.atoms.iter().map(|atom| atom.id.clone()).collect();
        candidate.validate().map_err(invalid)?;
        return Ok(candidate);
    }
    Err(invalid(
        "P-27.4.2 deleted cage has no valence-complete Kekule form".into(),
    ))
}

fn name_generic_c60_nor(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-27.4.2/P-27.4.5, PDF p. 281: identify the supplied graph as an
    // induced subgraph of the numbered C60 cage. This covers adjacent blocks,
    // isolated atoms, and shared surviving neighbors without assuming a
    // particular deletion count. Every embedding contributes its complement
    // locant set, from which the lowest set is selected.
    name_generic_nor_parent(
        graph,
        60,
        C60_BONDS,
        "(C60-Ih)[5,6]fullerene",
        "C60",
        FullerenePinBase::C60,
    )
}

fn name_generic_c70_nor(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-27.4.2: recover the deleted C70 locant complement from every induced
    // embedding, then choose the lowest complete set.
    name_generic_nor_parent(
        graph,
        70,
        C70_BONDS,
        "(C70-D5h(6))[5,6]fullerene",
        "C70",
        FullerenePinBase::C70,
    )
}

fn name_generic_nor_parent(
    graph: &ChemicalGraphV1,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<String, NamingFailure> {
    if graph.atoms.is_empty() || graph.atoms.len() >= atom_count {
        return Err(unsupported_modified(format!(
            "P-27.4.2 nor {parent_label} requires a nonempty proper subgraph of the cage"
        )));
    }
    if graph.atoms.iter().any(|atom| {
        atom.atomic_number != 6
            || atom.isotope.is_some()
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
    }) {
        return Err(unsupported_modified(
            "P-27.4.2 carbon norfullerene route requires neutral ordinary carbon atoms",
        ));
    }
    let bond_order = |kind: BondKind| match kind {
        BondKind::Single => Some(1usize),
        BondKind::Double => Some(2),
        _ => None,
    };
    for atom in &graph.atoms {
        let Some(valence) = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom.id))
            .map(|bond| bond_order(bond.kind))
            .collect::<Option<Vec<_>>>()
            .map(|orders| orders.into_iter().sum::<usize>() + atom.implicit_hydrogens as usize)
        else {
            return Err(unsupported_modified(
                "P-27.4.2 carbon norfullerene requires ordinary single/double bonds",
            ));
        };
        if valence != 4 {
            return Err(unsupported_modified(
                "P-27.4.2 carbon norfullerene has a non-tetravalent carbon",
            ));
        }
    }
    let base = fullerene_graph(atom_count, parent_bonds, false)?;
    let mappings = induced_c60_assignments(graph, &base)?;
    let actual_adjacency = graph_adjacency(graph);
    let parent_rings = fullerene_five_six_membered_rings(pin_base);
    let mut candidates = mappings
        .into_iter()
        .filter(|mapping| {
            mapping_meets_fullerene_pin_threshold(
                graph,
                mapping,
                &actual_adjacency,
                &parent_rings,
                pin_base,
            )
        })
        .map(|mapping| {
            let retained = mapping
                .into_iter()
                .collect::<std::collections::HashSet<_>>();
            (0..atom_count)
                .filter(|index| !retained.contains(index))
                .map(|index| index + 1)
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    if candidates.is_empty() {
        return Err(unsupported_modified(format!(
            "graph is not an induced carbon subgraph of the P-27 {parent_label} cage"
        )));
    }
    candidates.sort();
    let locants = &candidates[0];
    Ok(format!(
        "{}{parent_suffix}",
        render_c60_nor_operation(locants)?
    ))
}

fn induced_c60_assignments(
    actual: &ChemicalGraphV1,
    base: &ChemicalGraphV1,
) -> Result<Vec<Vec<usize>>, NamingFailure> {
    // P-27.4.2 graph recognition: a norfullerene retains exactly every bond
    // whose two endpoints survive. This induced-subgraph search maps actual
    // atom storage positions to systematic C60 positions; identifiers never
    // participate in the chemical decision.
    c60_subgraph_assignments(actual, base, true)
}

fn spanning_c60_assignments(
    actual: &ChemicalGraphV1,
    base: &ChemicalGraphV1,
) -> Result<Vec<Vec<usize>>, NamingFailure> {
    // P-27.4.3: seco retains every parent atom but permits absent parent
    // edges. Actual edges must still map to C60 edges.
    if actual.atoms.len() != base.atoms.len() {
        return Ok(Vec::new());
    }
    c60_subgraph_assignments(actual, base, false)
}

fn graph_adjacency(graph: &ChemicalGraphV1) -> Vec<std::collections::HashSet<usize>> {
    let indices = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<std::collections::HashMap<_, _>>();
    let mut output = vec![std::collections::HashSet::new(); graph.atoms.len()];
    for bond in &graph.bonds {
        let left = indices[bond.atoms[0].as_str()];
        let right = indices[bond.atoms[1].as_str()];
        output[left].insert(right);
        output[right].insert(left);
    }
    output
}

fn c60_subgraph_assignments(
    actual: &ChemicalGraphV1,
    base: &ChemicalGraphV1,
    induced: bool,
) -> Result<Vec<Vec<usize>>, NamingFailure> {
    let actual_adjacency = graph_adjacency(actual);
    let base_adjacency = graph_adjacency(base);
    if actual_adjacency.iter().any(|neighbors| neighbors.len() > 3) {
        return Ok(Vec::new());
    }
    let mut mapping = vec![None; actual.atoms.len()];
    let mut used = vec![false; base.atoms.len()];
    let mut output = Vec::new();
    // P-27.2.1 numbered-cage embedding is independent of atom storage
    // order. On a nor fragment, distances to the degree-deficient boundary
    // distinguish a much better first atom than an arbitrary final array
    // element; choosing the rarest such signature avoids an exponential
    // reorder penalty without changing the accepted mappings.
    let boundary = actual_adjacency
        .iter()
        .enumerate()
        .filter_map(|(index, neighbors)| (neighbors.len() < 3).then_some(index))
        .collect::<Vec<_>>();
    let root = if boundary.is_empty() {
        (0..actual_adjacency.len())
            .max_by_key(|node| actual_adjacency[*node].len())
            .unwrap_or(0)
    } else {
        let signatures = (0..actual_adjacency.len())
            .map(|start| {
                let mut distances = vec![usize::MAX; actual_adjacency.len()];
                distances[start] = 0;
                let mut queue = std::collections::VecDeque::from([start]);
                while let Some(node) = queue.pop_front() {
                    for neighbor in &actual_adjacency[node] {
                        if distances[*neighbor] == usize::MAX {
                            distances[*neighbor] = distances[node] + 1;
                            queue.push_back(*neighbor);
                        }
                    }
                }
                let mut signature = boundary
                    .iter()
                    .map(|node| distances[*node])
                    .collect::<Vec<_>>();
                signature.sort_unstable();
                signature
            })
            .collect::<Vec<_>>();
        (0..actual_adjacency.len())
            .min_by_key(|node| {
                (
                    signatures
                        .iter()
                        .filter(|signature| *signature == &signatures[*node])
                        .count(),
                    std::cmp::Reverse(actual_adjacency[*node].len()),
                    signatures[*node].clone(),
                )
            })
            .unwrap_or(0)
    };

    fn visit(
        actual_adjacency: &[std::collections::HashSet<usize>],
        base_adjacency: &[std::collections::HashSet<usize>],
        mapping: &mut [Option<usize>],
        used: &mut [bool],
        output: &mut Vec<Vec<usize>>,
        induced: bool,
        root: usize,
    ) {
        if mapping.iter().all(Option::is_some) {
            output.push(
                mapping
                    .iter()
                    .map(|mapped| mapped.expect("complete C60 induced mapping"))
                    .collect(),
            );
            return;
        }
        // Follow the connected mapped frontier whenever possible. This turns
        // each step after the first into at most three cage candidates and
        // keeps high C60 symmetry tractable.
        let node = if mapping.iter().all(Option::is_none) {
            root
        } else {
            (0..mapping.len())
                .filter(|node| mapping[*node].is_none())
                .max_by_key(|node| {
                    (
                        actual_adjacency[*node]
                            .iter()
                            .filter(|neighbor| mapping[**neighbor].is_some())
                            .count(),
                        actual_adjacency[*node].len(),
                    )
                })
                .expect("an unmapped norfullerene atom exists")
        };
        for candidate in 0..base_adjacency.len() {
            if used[candidate]
                || actual_adjacency[node].len() > base_adjacency[candidate].len()
                || mapping.iter().enumerate().any(|(other, mapped)| {
                    mapped.is_some_and(|mapped| {
                        let actual_edge = actual_adjacency[node].contains(&other);
                        let base_edge = base_adjacency[candidate].contains(&mapped);
                        (actual_edge && !base_edge) || (induced && !actual_edge && base_edge)
                    })
                })
            {
                continue;
            }
            let unmapped_actual_neighbors = actual_adjacency[node]
                .iter()
                .filter(|neighbor| mapping[**neighbor].is_none())
                .count();
            let available_base_neighbors = base_adjacency[candidate]
                .iter()
                .filter(|neighbor| !used[**neighbor])
                .count();
            if unmapped_actual_neighbors > available_base_neighbors {
                continue;
            }
            mapping[node] = Some(candidate);
            used[candidate] = true;
            visit(
                actual_adjacency,
                base_adjacency,
                mapping,
                used,
                output,
                induced,
                root,
            );
            used[candidate] = false;
            mapping[node] = None;
        }
    }

    visit(
        &actual_adjacency,
        &base_adjacency,
        &mut mapping,
        &mut used,
        &mut output,
        induced,
        root,
    );
    Ok(output)
}

const C60_REPLACEMENT_ELEMENTS: &[Element] = &[
    Element::B,
    Element::Al,
    Element::Ga,
    Element::In,
    Element::Tl,
    Element::Si,
    Element::Ge,
    Element::Sn,
    Element::Pb,
    Element::N,
    Element::P,
    Element::As,
    Element::Sb,
    Element::Bi,
    Element::O,
    Element::S,
    Element::Se,
    Element::Te,
    Element::Po,
    // P-27.5.1, PDF p. 283: replacement is not restricted to the
    // elements whose standard bonding number is already three or four.
    // Halogens can participate when lambda notation states the required
    // tricoordinate or higher bonding number.
    Element::F,
    Element::Cl,
    Element::Br,
    Element::I,
    Element::At,
];

fn parse_generic_c60_replacement_nor(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.5.2, PDF p. 283: replacement prefixes are cited before
    // structure-modifying prefixes, but nor locants are minimized before
    // replacement locants.
    parse_generic_replacement_nor_parent(
        name,
        "(C60-Ih)[5,6]fullerene",
        60,
        C60_BONDS,
        "C60",
        FullerenePinBase::C60,
    )
}

fn parse_generic_c70_replacement_nor(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    parse_generic_replacement_nor_parent(
        name,
        "(C70-D5h(6))[5,6]fullerene",
        70,
        C70_BONDS,
        "C70",
        FullerenePinBase::C70,
    )
}

fn parse_generic_replacement_nor_parent(
    name: &str,
    cage: &str,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<P27FullereneParse, NamingFailure> {
    let body = name
        .strip_suffix(cage)
        .ok_or_else(|| unsupported_modified(name))?;
    let (before_nor_term, nor_term) = body
        .rsplit_once('-')
        .ok_or_else(|| unsupported_modified(name))?;
    if nor_term != "nor" && !nor_term.ends_with("nor") {
        return Err(unsupported_modified(name));
    }
    let (replacement_body, nor_locants) = before_nor_term
        .rsplit_once('-')
        .ok_or_else(|| unsupported_modified(name))?;
    let nor = parse_nor_operation_for(
        &format!("{nor_locants}-{nor_term}"),
        atom_count,
        parent_label,
    )?;
    let (hydrogen, replacements) =
        parse_replacement_body_for(replacement_body, atom_count, parent_label)?;
    if replacements
        .iter()
        .any(|(locant, _, _)| nor.contains(locant))
        || hydrogen.iter().any(|locant| nor.contains(locant))
    {
        return Err(invalid(
            "P-27.5.2 a nor-deleted atom cannot carry replacement or indicated-H locants".into(),
        ));
    }
    let graph = replacement_nor_parent_graph(
        atom_count,
        parent_bonds,
        parent_label,
        &hydrogen,
        &replacements,
        &nor,
    )?;
    let canonical_name = name_generic_replacement_nor_parent(
        &graph,
        atom_count,
        parent_bonds,
        cage,
        parent_label,
        pin_base,
    )?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.5.2 replacement/nor name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions("replacement-nor"),
    })
}

fn replacement_nor_parent_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
    hydrogen: &[usize],
    replacements: &[(usize, u8, Element)],
    nor: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = fullerene_graph(atom_count, parent_bonds, false)?;
    let deleted = nor
        .iter()
        .map(|locant| format!("a{locant}"))
        .collect::<Vec<_>>();
    remove_atoms(
        &mut graph,
        &deleted.iter().map(String::as_str).collect::<Vec<_>>(),
    )?;
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    let mut excluded = hydrogen
        .iter()
        .map(|locant| format!("a{locant}"))
        .collect::<Vec<_>>();
    for (locant, bonding, element) in replacements {
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == format!("a{locant}"))
            .ok_or_else(|| invalid("replacement atom was deleted by nor".into()))?;
        atom.atomic_number = atomic_number(*element);
        atom.implicit_hydrogens = 0;
        if *bonding == 3 {
            excluded.push(atom.id.clone());
        } else if *bonding != 4 {
            return Err(unsupported_modified(format!(
                "P-27.5.2 current {parent_label} replacement/nor route requires bonding number 3 or 4"
            )));
        }
    }
    excluded.sort();
    excluded.dedup();
    assign_kekule_with_required_saturated_atoms(&mut graph, &excluded)?;
    for (locant, bonding, _) in replacements {
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == format!("a{locant}"))
            .expect("replacement atom survives nor");
        let bond_order_sum = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom.id))
            .map(|bond| match bond.kind {
                BondKind::Single => 1usize,
                BondKind::Double => 2,
                _ => 0,
            })
            .sum::<usize>();
        atom.implicit_hydrogens = (*bonding as usize)
            .checked_sub(bond_order_sum)
            .ok_or_else(|| invalid("replacement bonding number is below cage bond order".into()))?
            as u8;
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn name_generic_c60_replacement_nor(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-27.5.2: identify the heteroatom-bearing graph as an induced C60
    // fragment, compare the nor complement before replacement locants, then
    // reconstruct the attributed graph before accepting a candidate.
    name_generic_replacement_nor_parent(
        graph,
        60,
        C60_BONDS,
        "(C60-Ih)[5,6]fullerene",
        "C60",
        FullerenePinBase::C60,
    )
}

fn name_generic_c70_replacement_nor(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    name_generic_replacement_nor_parent(
        graph,
        70,
        C70_BONDS,
        "(C70-D5h(6))[5,6]fullerene",
        "C70",
        FullerenePinBase::C70,
    )
}

fn name_generic_replacement_nor_parent(
    graph: &ChemicalGraphV1,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<String, NamingFailure> {
    if graph.atoms.is_empty() || graph.atoms.len() >= atom_count {
        return Err(unsupported_modified(format!(
            "P-27.5.2 replacement/nor requires a proper nonempty {parent_label} fragment"
        )));
    }
    let replacements = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            (atom.atomic_number != 6).then(|| {
                let element = element_from_atomic_number(atom.atomic_number).map_err(invalid)?;
                if !C60_REPLACEMENT_ELEMENTS.contains(&element)
                    || atom.formal_charge != 0
                    || atom.radical != RadicalState::None
                {
                    return Err(unsupported_modified(
                        "P-27.5.2 replacement atom is outside the neutral a-prefix table",
                    ));
                }
                let bonding = graph
                    .bonds
                    .iter()
                    .filter(|bond| bond.atoms.contains(&atom.id))
                    .map(|bond| match bond.kind {
                        BondKind::Single => Ok(1u8),
                        BondKind::Double => Ok(2),
                        _ => Err(unsupported_modified(
                            "P-27.5.2 replacement/nor requires single/double bonds",
                        )),
                    })
                    .sum::<Result<u8, _>>()?
                    + atom.implicit_hydrogens;
                if !matches!(bonding, 3 | 4) {
                    return Err(unsupported_modified(
                        "P-27.5.2 replacement bonding number is not 3 or 4",
                    ));
                }
                Ok((index, element, bonding))
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    if replacements.is_empty() {
        return Err(unsupported_modified(
            "P-27.5.2 route requires at least one replacement atom",
        ));
    }
    let indicated = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            (atom.atomic_number == 6 && atom.implicit_hydrogens > 0).then_some(index)
        })
        .collect::<Vec<_>>();
    let mut restored = graph.clone();
    for atom in &mut restored.atoms {
        atom.atomic_number = 6;
        atom.formal_charge = 0;
        atom.implicit_hydrogens = 0;
    }
    let base = fullerene_graph(atom_count, parent_bonds, false)?;
    let mappings = induced_c60_assignments(&restored, &base)?;
    let restored_adjacency = graph_adjacency(&restored);
    let parent_rings = fullerene_five_six_membered_rings(pin_base);
    let mut candidates =
        Vec::<(Vec<usize>, Vec<(usize, u8, usize, u8, Element)>, Vec<usize>)>::new();
    for mapping in mappings {
        if !mapping_meets_fullerene_pin_threshold(
            &restored,
            &mapping,
            &restored_adjacency,
            &parent_rings,
            pin_base,
        ) {
            continue;
        }
        let retained = mapping.iter().copied().collect::<HashSet<_>>();
        let nor = (0..atom_count)
            .filter(|parent| !retained.contains(parent))
            .map(|parent| parent + 1)
            .collect::<Vec<_>>();
        let mut sites = replacements
            .iter()
            .map(|(actual, element, bonding)| {
                (
                    heteroatom_seniority(*element),
                    atomic_number(*element),
                    mapping[*actual] + 1,
                    *bonding,
                    *element,
                )
            })
            .collect::<Vec<_>>();
        sites.sort_by_key(|(seniority, _, locant, _, _)| (*seniority, *locant));
        let mut observed_hydrogen = indicated
            .iter()
            .map(|actual| mapping[*actual] + 1)
            .collect::<Vec<_>>();
        observed_hydrogen.sort_unstable();
        let reconstruction_sites = sites
            .iter()
            .map(|(_, _, locant, bonding, element)| (*locant, *bonding, *element))
            .collect::<Vec<_>>();
        // P-27.4.2 does not cite every hydrogen added merely to satisfy a
        // valence exposed by nor. Try the uncited form first; retain an
        // indicated-H set only when it is necessary to reproduce the
        // attributed bonding pattern.
        let mut hydrogen_options = vec![Vec::new(), observed_hydrogen];
        hydrogen_options.sort();
        hydrogen_options.dedup();
        for hydrogen in hydrogen_options {
            if replacement_nor_parent_graph(
                atom_count,
                parent_bonds,
                parent_label,
                &hydrogen,
                &reconstruction_sites,
                &nor,
            )
            .and_then(|rebuilt| rebuilt.is_isomorphic_to(graph).map_err(invalid))
            .unwrap_or(false)
            {
                candidates.push((nor.clone(), sites.clone(), hydrogen));
            }
        }
    }
    candidates.sort_by_key(|(nor, sites, hydrogen)| {
        (
            nor.clone(),
            sites
                .iter()
                .map(|(seniority, atomic_number, locant, bonding, _)| {
                    (*seniority, *atomic_number, *locant, *bonding)
                })
                .collect::<Vec<_>>(),
            hydrogen.clone(),
        )
    });
    let (nor, sites, hydrogen) = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified(format!(
            "graph is not a recoverable P-27.5.2 replacement/nor {parent_label}"
        ))
    })?;
    Ok(format!(
        "{}-{}{parent_suffix}",
        render_c60_replacement_body(&hydrogen, &sites)?,
        render_c60_nor_operation(&nor)?
    ))
}

fn parse_generic_c60_replacement_seco(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.5.2, PDF p. 283: replacement is cited before seco, whereas the
    // complete seco pair set controls the first locant comparison.
    parse_generic_replacement_seco_parent(
        name,
        "(C60-Ih)[5,6]fullerene",
        60,
        C60_BONDS,
        "C60",
        FullerenePinBase::C60,
    )
}

fn parse_generic_c70_replacement_seco(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    parse_generic_replacement_seco_parent(
        name,
        "(C70-D5h(6))[5,6]fullerene",
        70,
        C70_BONDS,
        "C70",
        FullerenePinBase::C70,
    )
}

fn parse_generic_replacement_seco_parent(
    name: &str,
    cage: &str,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<P27FullereneParse, NamingFailure> {
    let body = name
        .strip_suffix(cage)
        .ok_or_else(|| unsupported_modified(name))?;
    let (before_seco_term, seco_term) = body
        .rsplit_once('-')
        .ok_or_else(|| unsupported_modified(name))?;
    if seco_term != "seco" && !seco_term.ends_with("seco") {
        return Err(unsupported_modified(name));
    }
    let (replacement_body, seco_locants) = before_seco_term
        .rsplit_once('-')
        .ok_or_else(|| unsupported_modified(name))?;
    let seco = parse_seco_operation_for(
        &format!("{seco_locants}-{seco_term}"),
        parent_bonds,
        parent_label,
    )?;
    let (hydrogen, replacements) =
        parse_replacement_body_for(replacement_body, atom_count, parent_label)?;
    let graph = replacement_seco_parent_graph(
        atom_count,
        parent_bonds,
        parent_label,
        &hydrogen,
        &replacements,
        &seco,
    )?;
    let canonical_name = name_generic_replacement_seco_parent(
        &graph,
        atom_count,
        parent_bonds,
        cage,
        parent_label,
        pin_base,
    )?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.5.2 replacement/seco name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions("replacement-seco"),
    })
}

fn replacement_seco_parent_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
    hydrogen: &[usize],
    replacements: &[(usize, u8, Element)],
    seco: &[[usize; 2]],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = fullerene_graph(atom_count, parent_bonds, false)?;
    for [left, right] in seco {
        remove_bond(&mut graph, &format!("a{left}"), &format!("a{right}"))?;
    }
    let mut excluded = hydrogen
        .iter()
        .map(|locant| format!("a{locant}"))
        .collect::<Vec<_>>();
    for (locant, bonding, element) in replacements {
        let atom = &mut graph.atoms[locant - 1];
        atom.atomic_number = atomic_number(*element);
        atom.implicit_hydrogens = 0;
        if *bonding == 3 {
            excluded.push(atom.id.clone());
        } else if *bonding != 4 {
            return Err(unsupported_modified(format!(
                "P-27.5.2 current {parent_label} replacement/seco route requires bonding number 3 or 4"
            )));
        }
    }
    excluded.sort();
    excluded.dedup();
    assign_kekule_with_required_saturated_atoms(&mut graph, &excluded)?;
    for (locant, bonding, _) in replacements {
        let id = graph.atoms[locant - 1].id.clone();
        let bond_order_sum = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&id))
            .map(|bond| match bond.kind {
                BondKind::Single => 1usize,
                BondKind::Double => 2,
                _ => 0,
            })
            .sum::<usize>();
        graph.atoms[locant - 1].implicit_hydrogens = (*bonding as usize)
            .checked_sub(bond_order_sum)
            .ok_or_else(|| invalid("replacement bonding number is below cage bond order".into()))?
            as u8;
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn name_generic_c60_replacement_seco(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-27.5.2: restore replacements to carbon, map the spanning C60
    // subgraph, compare missing-edge seco pairs before replacement sites,
    // and require exact attributed-graph reconstruction.
    name_generic_replacement_seco_parent(
        graph,
        60,
        C60_BONDS,
        "(C60-Ih)[5,6]fullerene",
        "C60",
        FullerenePinBase::C60,
    )
}

fn name_generic_c70_replacement_seco(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    name_generic_replacement_seco_parent(
        graph,
        70,
        C70_BONDS,
        "(C70-D5h(6))[5,6]fullerene",
        "C70",
        FullerenePinBase::C70,
    )
}

fn name_generic_replacement_seco_parent(
    graph: &ChemicalGraphV1,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
    pin_base: FullerenePinBase,
) -> Result<String, NamingFailure> {
    if graph.atoms.len() != atom_count || graph.bonds.len() >= parent_bonds.len() {
        return Err(unsupported_modified(format!(
            "P-27.5.2 replacement/seco requires all {parent_label} sites and a cleaved bond"
        )));
    }
    let replacements = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            (atom.atomic_number != 6).then(|| {
                let element = element_from_atomic_number(atom.atomic_number).map_err(invalid)?;
                if !C60_REPLACEMENT_ELEMENTS.contains(&element)
                    || atom.formal_charge != 0
                    || atom.radical != RadicalState::None
                {
                    return Err(unsupported_modified(
                        "P-27.5.2 replacement atom is outside the neutral a-prefix table",
                    ));
                }
                let bonding = graph
                    .bonds
                    .iter()
                    .filter(|bond| bond.atoms.contains(&atom.id))
                    .map(|bond| match bond.kind {
                        BondKind::Single => Ok(1u8),
                        BondKind::Double => Ok(2),
                        _ => Err(unsupported_modified(
                            "P-27.5.2 replacement/seco requires single/double bonds",
                        )),
                    })
                    .sum::<Result<u8, _>>()?
                    + atom.implicit_hydrogens;
                Ok((index, element, bonding))
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    if replacements.is_empty() {
        return Err(unsupported_modified(
            "P-27.5.2 route requires at least one replacement atom",
        ));
    }
    let indicated = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            (atom.atomic_number == 6 && atom.implicit_hydrogens > 0).then_some(index)
        })
        .collect::<Vec<_>>();
    let mut restored = graph.clone();
    for atom in &mut restored.atoms {
        atom.atomic_number = 6;
        atom.formal_charge = 0;
        atom.implicit_hydrogens = 0;
    }
    let base = fullerene_graph(atom_count, parent_bonds, false)?;
    let mappings = spanning_c60_assignments(&restored, &base)?;
    let adjacency = graph_adjacency(&restored);
    let parent_rings = fullerene_five_six_membered_rings(pin_base);
    let mut candidates = Vec::<(
        Vec<[usize; 2]>,
        Vec<(usize, u8, usize, u8, Element)>,
        Vec<usize>,
    )>::new();
    for mapping in mappings {
        if !mapping_meets_fullerene_pin_threshold(
            &restored,
            &mapping,
            &adjacency,
            &parent_rings,
            pin_base,
        ) {
            continue;
        }
        let mut inverse = vec![0usize; atom_count];
        for (actual, parent) in mapping.iter().copied().enumerate() {
            inverse[parent] = actual;
        }
        let mut seco = parent_bonds
            .iter()
            .filter_map(|(left, right, _)| {
                (!adjacency[inverse[left - 1]].contains(&inverse[right - 1]))
                    .then_some([*left, *right])
            })
            .collect::<Vec<_>>();
        seco.iter_mut().for_each(|pair| pair.sort_unstable());
        seco.sort_unstable();
        if seco.is_empty() {
            continue;
        }
        let mut sites = replacements
            .iter()
            .map(|(actual, element, bonding)| {
                (
                    heteroatom_seniority(*element),
                    atomic_number(*element),
                    mapping[*actual] + 1,
                    *bonding,
                    *element,
                )
            })
            .collect::<Vec<_>>();
        sites.sort_by_key(|(seniority, _, locant, _, _)| (*seniority, *locant));
        let mut observed_hydrogen = indicated
            .iter()
            .map(|actual| mapping[*actual] + 1)
            .collect::<Vec<_>>();
        observed_hydrogen.sort_unstable();
        let reconstruction_sites = sites
            .iter()
            .map(|(_, _, locant, bonding, element)| (*locant, *bonding, *element))
            .collect::<Vec<_>>();
        let mut hydrogen_options = vec![Vec::new(), observed_hydrogen];
        hydrogen_options.sort();
        hydrogen_options.dedup();
        for hydrogen in hydrogen_options {
            if replacement_seco_parent_graph(
                atom_count,
                parent_bonds,
                parent_label,
                &hydrogen,
                &reconstruction_sites,
                &seco,
            )
            .and_then(|rebuilt| rebuilt.is_isomorphic_to(graph).map_err(invalid))
            .unwrap_or(false)
            {
                candidates.push((seco.clone(), sites.clone(), hydrogen));
            }
        }
    }
    candidates.sort_by_key(|(seco, sites, hydrogen)| {
        (
            seco.clone(),
            sites
                .iter()
                .map(|(seniority, atomic_number, locant, bonding, _)| {
                    (*seniority, *atomic_number, *locant, *bonding)
                })
                .collect::<Vec<_>>(),
            hydrogen.clone(),
        )
    });
    let (seco, sites, hydrogen) = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified(format!(
            "graph is not a recoverable P-27.5.2 replacement/seco {parent_label}"
        ))
    })?;
    Ok(format!(
        "{}-{}{parent_suffix}",
        render_c60_replacement_body(&hydrogen, &sites)?,
        render_c60_seco_operation(&seco)?
    ))
}

fn parse_generic_c60_replacement_cyclo(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.4.4/P-27.5.2, PDF pp. 282-283: cyclo controls locants before
    // replacement, while replacement is cited before cyclo.
    parse_generic_replacement_cyclo_parent(name, "(C60-Ih)[5,6]fullerene", 60, C60_BONDS, "C60")
}

fn parse_generic_c70_replacement_cyclo(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    parse_generic_replacement_cyclo_parent(name, "(C70-D5h(6))[5,6]fullerene", 70, C70_BONDS, "C70")
}

fn parse_generic_replacement_cyclo_parent(
    name: &str,
    cage: &str,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
) -> Result<P27FullereneParse, NamingFailure> {
    let body = name
        .strip_suffix(cage)
        .ok_or_else(|| unsupported_modified(name))?;
    let (before_cyclo, operation) = body
        .rsplit_once('-')
        .ok_or_else(|| unsupported_modified(name))?;
    if operation != "cyclo" {
        return Err(unsupported_modified(name));
    }
    let (replacement_body, endpoints) = before_cyclo
        .rsplit_once('-')
        .ok_or_else(|| unsupported_modified(name))?;
    let (left, right) =
        parse_two_fullerene_locants(endpoints, "P-27.4.4 cyclo", atom_count, parent_label)?;
    let (hydrogen, replacements) =
        parse_replacement_body_for(replacement_body, atom_count, parent_label)?;
    let graph = replacement_cyclo_parent_graph(
        atom_count,
        parent_bonds,
        parent_label,
        &hydrogen,
        &replacements,
        [left, right],
    )?;
    let canonical_name = name_generic_replacement_cyclo_parent(
        &graph,
        atom_count,
        parent_bonds,
        cage,
        parent_label,
    )?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.5.2 replacement/cyclo name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions("replacement-cyclo"),
    })
}

fn replacement_cyclo_parent_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
    hydrogen: &[usize],
    replacements: &[(usize, u8, Element)],
    cyclo: [usize; 2],
) -> Result<ChemicalGraphV1, NamingFailure> {
    if parent_bonds.iter().any(|(left, right, _)| {
        (*left == cyclo[0] && *right == cyclo[1]) || (*left == cyclo[1] && *right == cyclo[0])
    }) {
        return Err(invalid(format!(
            "P-27.4.4 cyclo endpoints must not already be bonded in {parent_label}"
        )));
    }
    let mut graph = fullerene_graph(atom_count, parent_bonds, false)?;
    for (locant, _, element) in replacements {
        graph.atoms[locant - 1].atomic_number = atomic_number(*element);
        graph.atoms[locant - 1].implicit_hydrogens = 0;
    }
    add_single_bond(
        &mut graph,
        &format!("a{}", cyclo[0]),
        &format!("a{}", cyclo[1]),
    )?;
    let mut excluded = hydrogen
        .iter()
        .chain(cyclo.iter())
        .map(|locant| format!("a{locant}"))
        .collect::<Vec<_>>();
    for (locant, bonding, _) in replacements {
        if *bonding == 3 {
            excluded.push(format!("a{locant}"));
        } else if *bonding != 4 {
            return Err(unsupported_modified(
                "P-27.5.2 replacement/cyclo requires bonding number 3 or 4",
            ));
        }
    }
    excluded.sort();
    excluded.dedup();
    assign_kekule_matching(&mut graph, &excluded)?;
    for (locant, bonding, _) in replacements {
        let id = graph.atoms[locant - 1].id.clone();
        let order = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&id))
            .map(|bond| if bond.kind == BondKind::Double { 2 } else { 1 })
            .sum::<usize>();
        graph.atoms[locant - 1].implicit_hydrogens = (*bonding as usize)
            .checked_sub(order)
            .ok_or_else(|| invalid("replacement bonding number is below cage bond order".into()))?
            as u8;
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn name_generic_c60_replacement_cyclo(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-27.5.2: remove the candidate new bond, recover C60, compare cyclo
    // endpoints before replacement sites, and reconstruct before acceptance.
    name_generic_replacement_cyclo_parent(graph, 60, C60_BONDS, "(C60-Ih)[5,6]fullerene", "C60")
}

fn name_generic_c70_replacement_cyclo(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    name_generic_replacement_cyclo_parent(graph, 70, C70_BONDS, "(C70-D5h(6))[5,6]fullerene", "C70")
}

fn name_generic_replacement_cyclo_parent(
    graph: &ChemicalGraphV1,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
) -> Result<String, NamingFailure> {
    if graph.atoms.len() != atom_count || graph.bonds.len() != parent_bonds.len() + 1 {
        return Err(unsupported_modified(format!(
            "P-27.5.2 replacement/cyclo requires one added bond on {parent_label}"
        )));
    }
    let replacements = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            (atom.atomic_number != 6).then(|| {
                let element = element_from_atomic_number(atom.atomic_number).map_err(invalid)?;
                if !C60_REPLACEMENT_ELEMENTS.contains(&element) {
                    return Err(unsupported_modified(
                        "replacement atom is outside the neutral a-prefix table",
                    ));
                }
                let bonding = graph
                    .bonds
                    .iter()
                    .filter(|bond| bond.atoms.contains(&atom.id))
                    .map(|bond| if bond.kind == BondKind::Double { 2 } else { 1 })
                    .sum::<u8>()
                    + atom.implicit_hydrogens;
                Ok((index, element, bonding))
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    if replacements.is_empty() {
        return Err(unsupported_modified(
            "P-27.5.2 replacement/cyclo needs a replacement atom",
        ));
    }
    let mut restored = graph.clone();
    for atom in &mut restored.atoms {
        atom.atomic_number = 6;
        atom.implicit_hydrogens = 0;
    }
    let base = fullerene_graph(atom_count, parent_bonds, false)?;
    let indices = restored
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut candidates = Vec::new();
    for removed in 0..restored.bonds.len() {
        let endpoints = restored.bonds[removed]
            .atoms
            .iter()
            .map(|id| indices[id.as_str()])
            .collect::<Vec<_>>();
        let mut opened = restored.clone();
        opened.bonds.remove(removed);
        for mapping in induced_c60_assignments(&opened, &base)? {
            let mut cyclo = [mapping[endpoints[0]] + 1, mapping[endpoints[1]] + 1];
            cyclo.sort_unstable();
            let mut sites = replacements
                .iter()
                .map(|(actual, element, bonding)| {
                    (
                        heteroatom_seniority(*element),
                        atomic_number(*element),
                        mapping[*actual] + 1,
                        *bonding,
                        *element,
                    )
                })
                .collect::<Vec<_>>();
            sites.sort_by_key(|site| (site.0, site.2));
            let rebuild_sites = sites
                .iter()
                .map(|site| (site.2, site.3, site.4))
                .collect::<Vec<_>>();
            if replacement_cyclo_parent_graph(
                atom_count,
                parent_bonds,
                parent_label,
                &[],
                &rebuild_sites,
                cyclo,
            )
            .and_then(|rebuilt| rebuilt.is_isomorphic_to(graph).map_err(invalid))
            .unwrap_or(false)
            {
                candidates.push((cyclo, sites));
            }
        }
    }
    candidates.sort_by_key(|(cyclo, sites)| {
        (
            *cyclo,
            sites
                .iter()
                .map(|site| (site.0, site.1, site.2, site.3))
                .collect::<Vec<_>>(),
        )
    });
    candidates.dedup();
    let (cyclo, sites) = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified(format!(
            "graph is not a recoverable P-27.5.2 replacement/cyclo {parent_label}"
        ))
    })?;
    Ok(format!(
        "{}-{},{}-cyclo{parent_suffix}",
        render_c60_replacement_body(&[], &sites)?,
        cyclo[0],
        cyclo[1]
    ))
}

fn parse_generic_c60_replacement_fullerane(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.5.1, PDF p. 283: when double bonds are not possible the saturated
    // parent ending is `fullerane`; skeletal replacement otherwise follows
    // the same a-prefix and lowest-locant rules.
    parse_generic_replacement_fullerane_parent(name, "(C60-Ih)[5,6]fullerane", 60, C60_BONDS, "C60")
}

fn parse_generic_c70_replacement_fullerane(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    parse_generic_replacement_fullerane_parent(
        name,
        "(C70-D5h(6))[5,6]fullerane",
        70,
        C70_BONDS,
        "C70",
    )
}

fn parse_generic_replacement_fullerane_parent(
    name: &str,
    parent_suffix: &str,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
) -> Result<P27FullereneParse, NamingFailure> {
    let body = name
        .strip_suffix(parent_suffix)
        .ok_or_else(|| unsupported_modified(name))?;
    let (indicated_hydrogen, replacements) =
        parse_replacement_body_for(body, atom_count, parent_label)?;
    if !indicated_hydrogen.is_empty() {
        return Err(invalid(
            "P-27.5.1 saturated fullerane hydrogens are not indicated-H descriptors".into(),
        ));
    }
    let graph = replacement_fullerane_parent_graph(atom_count, parent_bonds, &replacements)?;
    let canonical_name = name_generic_replacement_fullerane_parent(
        &graph,
        atom_count,
        parent_bonds,
        parent_suffix,
        parent_label,
    )?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.5.1 replacement fullerane; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: replacement_decisions("replacement fullerane", replacements.len() == atom_count),
    })
}

fn replacement_fullerane_parent_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    replacements: &[(usize, u8, Element)],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = fullerene_graph(atom_count, parent_bonds, true)?;
    for (locant, bonding, element) in replacements {
        let atom = &mut graph.atoms[locant - 1];
        atom.atomic_number = atomic_number(*element);
        let degree = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom.id))
            .count();
        atom.implicit_hydrogens = (*bonding as usize)
            .checked_sub(degree)
            .ok_or_else(|| invalid("replacement bonding number is below cage degree".into()))?
            as u8;
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn name_generic_c60_replacement_fullerane(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    // P-27.5.1: restore heteroatoms to saturated carbon, enumerate every C60
    // symmetry mapping, and compare replacement locants by heteroatom
    // seniority before rendering the `fullerane` ending.
    name_generic_replacement_fullerane_parent(graph, 60, C60_BONDS, "(C60-Ih)[5,6]fullerane", "C60")
}

fn name_generic_c70_replacement_fullerane(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    name_generic_replacement_fullerane_parent(
        graph,
        70,
        C70_BONDS,
        "(C70-D5h(6))[5,6]fullerane",
        "C70",
    )
}

fn name_generic_replacement_fullerane_parent(
    graph: &ChemicalGraphV1,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
) -> Result<String, NamingFailure> {
    if graph.atoms.len() != atom_count
        || graph.bonds.len() != parent_bonds.len()
        || graph.bonds.iter().any(|bond| bond.kind != BondKind::Single)
    {
        return Err(unsupported_modified(format!(
            "P-27.5.1 replacement fullerane requires the saturated {parent_label} cage"
        )));
    }
    let replacements = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            (atom.atomic_number != 6).then(|| {
                let element = element_from_atomic_number(atom.atomic_number).map_err(invalid)?;
                if !C60_REPLACEMENT_ELEMENTS.contains(&element)
                    || atom.formal_charge != 0
                    || atom.radical != RadicalState::None
                {
                    return Err(unsupported_modified(
                        "replacement fullerane atom is outside the neutral a-prefix table",
                    ));
                }
                let bonding = graph
                    .bonds
                    .iter()
                    .filter(|bond| bond.atoms.contains(&atom.id))
                    .count() as u8
                    + atom.implicit_hydrogens;
                Ok((index, element, bonding))
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    if replacements.is_empty() {
        return Err(unsupported_modified(
            "P-27.5.1 replacement fullerane needs a heteroatom",
        ));
    }
    let mut restored = graph.clone();
    for atom in &mut restored.atoms {
        atom.atomic_number = 6;
        atom.formal_charge = 0;
        atom.implicit_hydrogens = 1;
    }
    let base = fullerene_graph(atom_count, parent_bonds, true)?;
    let mappings = isomorphism_assignments(&base, &restored).map_err(invalid)?;
    let mut candidates = mappings
        .into_iter()
        .map(|mapping| {
            let mut sites = replacements
                .iter()
                .map(|(actual, element, bonding)| {
                    (
                        heteroatom_seniority(*element),
                        atomic_number(*element),
                        mapping
                            .iter()
                            .position(|mapped| mapped == actual)
                            .expect("C60 fullerane mapping contains replacement site")
                            + 1,
                        *bonding,
                        *element,
                    )
                })
                .collect::<Vec<_>>();
            sites.sort_by_key(|site| (site.0, site.2));
            sites
        })
        .collect::<Vec<_>>();
    candidates.sort_by_key(|sites| {
        sites
            .iter()
            .map(|site| (site.0, site.1, site.2, site.3))
            .collect::<Vec<_>>()
    });
    let sites = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified(format!(
            "saturated replacement cage is not the numbered {parent_label}"
        ))
    })?;
    Ok(format!(
        "{}{parent_suffix}",
        render_replacement_body_for_parent(&[], &sites, atom_count)?
    ))
}

fn parse_generic_c60_replacement(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.5.1, PDF p. 283: skeletal replacement preserves C60 topology,
    // uses ordinary `a` replacement prefixes in heteroatom seniority order,
    // and cites a nonstandard bonding number with lambda notation.
    parse_generic_replacement_parent(name, "(C60-Ih)[5,6]fullerene", 60, C60_BONDS, "C60")
}

fn parse_generic_c70_replacement(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.5.1 replacement is defined on a selected numbered fullerene
    // parent. C70 therefore uses its P-27.2.1 bond table and symmetry group,
    // not C60 locant validation.
    parse_generic_replacement_parent(name, "(C70-D5h(6))[5,6]fullerene", 70, C70_BONDS, "C70")
}

fn parse_generic_replacement_parent(
    name: &str,
    parent_suffix: &str,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_label: &str,
) -> Result<P27FullereneParse, NamingFailure> {
    let body = name
        .strip_suffix(parent_suffix)
        .ok_or_else(|| unsupported_modified(name))?;
    let (indicated_hydrogen, replacements) =
        parse_replacement_body_for(body, atom_count, parent_label)?;
    let mut graph = fullerene_graph(atom_count, parent_bonds, false)?;
    let mut excluded = indicated_hydrogen
        .iter()
        .map(|locant| format!("a{locant}"))
        .collect::<Vec<_>>();
    for (locant, bonding, element) in &replacements {
        let atom = &mut graph.atoms[locant - 1];
        atom.atomic_number = atomic_number(*element);
        atom.implicit_hydrogens = 0;
        if *bonding == 3 {
            excluded.push(atom.id.clone());
        } else if *bonding < 3 {
            return Err(unsupported_modified(format!(
                "P-27.5.1 {parent_label} replacement bonding number is below the three cage bonds"
            )));
        }
    }
    excluded.sort();
    excluded.dedup();
    assign_kekule_matching(&mut graph, &excluded)?;
    for (locant, bonding, _) in &replacements {
        let id = graph.atoms[locant - 1].id.clone();
        let bond_order_sum = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&id))
            .map(|bond| match bond.kind {
                BondKind::Single => 1usize,
                BondKind::Double => 2,
                _ => 0,
            })
            .sum::<usize>();
        graph.atoms[locant - 1].implicit_hydrogens = (*bonding as usize)
            .checked_sub(bond_order_sum)
            .ok_or_else(|| invalid("replacement bonding number is below cage bond order".into()))?
            as u8;
    }
    for locant in &indicated_hydrogen {
        let id = graph.atoms[locant - 1].id.clone();
        let bond_order_sum = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&id))
            .map(|bond| match bond.kind {
                BondKind::Single => 1usize,
                BondKind::Double => 2,
                _ => 0,
            })
            .sum::<usize>();
        graph.atoms[locant - 1].implicit_hydrogens = (4usize.saturating_sub(bond_order_sum)) as u8;
    }
    graph.validate().map_err(invalid)?;
    let canonical_name = name_generic_replacement_parent(
        &graph,
        atom_count,
        parent_bonds,
        parent_suffix,
        parent_label,
    )?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.5.1 replacement name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: replacement_decisions("skeletal replacement", replacements.len() == atom_count),
    })
}

fn parse_replacement_body_for(
    body: &str,
    atom_count: usize,
    parent_label: &str,
) -> Result<(Vec<usize>, Vec<(usize, u8, Element)>), NamingFailure> {
    if let Some((element, count)) = parse_c60_replacement_term(body) {
        if count == 1 {
            return Ok((
                Vec::new(),
                vec![(1, standard_bonding_number(element), element)],
            ));
        }
        // P-27.5.1, PDF p. 283: when every cage carbon is replaced by
        // the same heteroatom, the multiplier applies to the complete
        // parent and individual locants are omitted (for example the
        // all-sila fullerene family in the fullerene recommendations).
        if count == atom_count {
            return Ok((
                Vec::new(),
                (1..=atom_count)
                    .map(|locant| (locant, standard_bonding_number(element), element))
                    .collect(),
            ));
        }
    }
    let mut fields = body.split('-').collect::<Vec<_>>();
    let mut indicated_hydrogen = Vec::new();
    if fields.first().is_some_and(|field| {
        field
            .split(',')
            .all(|locant| locant.strip_suffix('H').is_some())
    }) {
        indicated_hydrogen = fields
            .remove(0)
            .split(',')
            .map(|locant| {
                locant
                    .strip_suffix('H')
                    .expect("checked indicated-H suffix")
                    .parse::<usize>()
                    .map_err(|error| invalid(error.to_string()))
            })
            .collect::<Result<Vec<_>, _>>()?;
    }
    if fields.is_empty() || fields.len() % 2 != 0 {
        return Err(unsupported_modified(body));
    }
    let mut replacements = Vec::new();
    for pair in fields.chunks_exact(2) {
        let (element, expected) =
            parse_c60_replacement_term(pair[1]).ok_or_else(|| unsupported_modified(body))?;
        let locants = pair[0]
            .split(',')
            .map(|value| {
                let (locant, bonding) = value
                    .split_once('λ')
                    .map_or((value, None), |(locant, bonding)| (locant, Some(bonding)));
                let locant = locant
                    .parse::<usize>()
                    .map_err(|error| invalid(error.to_string()))?;
                let bonding = bonding
                    .map(str::parse::<u8>)
                    .transpose()
                    .map_err(|error| invalid(error.to_string()))?
                    .unwrap_or_else(|| standard_bonding_number(element));
                Ok((locant, bonding, element))
            })
            .collect::<Result<Vec<_>, NamingFailure>>()?;
        if locants.len() != expected {
            return Err(invalid(
                "P-27.5.1 replacement multiplier does not match its locants".into(),
            ));
        }
        replacements.extend(locants);
    }
    let mut occupied = replacements
        .iter()
        .map(|(locant, _, _)| *locant)
        .collect::<Vec<_>>();
    occupied.sort_unstable();
    if occupied.is_empty()
        || occupied
            .iter()
            .any(|locant| !(1..=atom_count).contains(locant))
        || occupied.windows(2).any(|pair| pair[0] == pair[1])
        || indicated_hydrogen
            .iter()
            .any(|locant| !(1..=atom_count).contains(locant))
    {
        return Err(invalid(format!(
            "P-27.5.1 {parent_label} replacement and indicated-H locants are invalid"
        )));
    }
    Ok((indicated_hydrogen, replacements))
}

fn parse_c60_replacement_term(term: &str) -> Option<(Element, usize)> {
    for &element in C60_REPLACEMENT_ELEMENTS {
        let prefix = a_prefix(element);
        if term == prefix {
            return Some((element, 1));
        }
        if let Some(multiplier) = term.strip_suffix(prefix)
            && let Ok(count) = parse_basic_numerical_term(multiplier)
            && count >= 2
        {
            return Some((element, count));
        }
    }
    None
}

fn name_generic_c60_replacement(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-27.5.1-.2, PDF pp. 283-284: restore every heteroatom to carbon,
    // enumerate C60 symmetry mappings, compare indicated-H locants and then
    // replacement locants in heteroatom seniority order, and render grouped
    // replacement prefixes with lambda only for nonstandard bonding numbers.
    name_generic_replacement_parent(graph, 60, C60_BONDS, "(C60-Ih)[5,6]fullerene", "C60")
}

fn name_generic_c70_replacement(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    name_generic_replacement_parent(graph, 70, C70_BONDS, "(C70-D5h(6))[5,6]fullerene", "C70")
}

fn name_generic_replacement_parent(
    graph: &ChemicalGraphV1,
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    parent_suffix: &str,
    parent_label: &str,
) -> Result<String, NamingFailure> {
    if graph.atoms.len() != atom_count || graph.bonds.len() != parent_bonds.len() {
        return Err(unsupported_modified(format!(
            "P-27.5.1 replacement route requires an otherwise complete {parent_label} cage"
        )));
    }
    let replacements = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            (atom.atomic_number != 6).then(|| {
                let element = element_from_atomic_number(atom.atomic_number).map_err(invalid)?;
                if !C60_REPLACEMENT_ELEMENTS.contains(&element)
                    || atom.formal_charge != 0
                    || atom.radical != RadicalState::None
                {
                    return Err(unsupported_modified(
                        "P-27.5.1 replacement atom is outside the neutral a-prefix table",
                    ));
                }
                let bonding = graph
                    .bonds
                    .iter()
                    .filter(|bond| bond.atoms.contains(&atom.id))
                    .map(|bond| match bond.kind {
                        BondKind::Single => Ok(1u8),
                        BondKind::Double => Ok(2),
                        _ => Err(unsupported_modified(
                            "P-27.5.1 replacement route requires single/double cage bonds",
                        )),
                    })
                    .sum::<Result<u8, _>>()?
                    + atom.implicit_hydrogens;
                // P-27.5.1/P-14.1.3: any bonding number at least equal to
                // the three cage bonds is representable. Values other than
                // the element's standard value are rendered with lambda;
                // do not collapse the source rule to the former λ3/λ4
                // implementation slice.
                if bonding < 3 {
                    return Err(unsupported_modified(format!(
                        "P-27.5.1 replacement bonding number {bonding} is below cage degree three"
                    )));
                }
                Ok((index, element, bonding))
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    if replacements.is_empty() {
        return Err(unsupported_modified(
            "P-27.5.1 route requires at least one skeletal replacement",
        ));
    }
    let indicated = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            (atom.atomic_number == 6 && atom.implicit_hydrogens > 0).then_some(index)
        })
        .collect::<Vec<_>>();
    let mut restored = graph.clone();
    for atom in &mut restored.atoms {
        atom.atomic_number = 6;
        atom.formal_charge = 0;
        atom.implicit_hydrogens = 0;
    }
    let base = fullerene_graph(atom_count, parent_bonds, false)?;
    let mappings = isomorphism_assignments(&base, &restored).map_err(invalid)?;
    let mut candidates = mappings
        .into_iter()
        .map(|mapping| {
            let mut hydrogen = indicated
                .iter()
                .map(|actual| {
                    mapping
                        .iter()
                        .position(|mapped| mapped == actual)
                        .expect("C60 mapping contains indicated-H atom")
                        + 1
                })
                .collect::<Vec<_>>();
            hydrogen.sort_unstable();
            let mut sites = replacements
                .iter()
                .map(|(actual, element, bonding)| {
                    (
                        heteroatom_seniority(*element),
                        atomic_number(*element),
                        mapping
                            .iter()
                            .position(|mapped| mapped == actual)
                            .expect("C60 mapping contains replacement site")
                            + 1,
                        *bonding,
                        *element,
                    )
                })
                .collect::<Vec<_>>();
            sites.sort_by_key(|(seniority, _, locant, _, _)| (*seniority, *locant));
            (hydrogen, sites)
        })
        .collect::<Vec<_>>();
    candidates.sort_by_key(|(hydrogen, sites)| {
        (
            sites
                .iter()
                .map(|(seniority, atomic_number, locant, bonding, _)| {
                    (*seniority, *atomic_number, *locant, *bonding)
                })
                .collect::<Vec<_>>(),
            hydrogen.clone(),
        )
    });
    let (hydrogen, sites) = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified(format!(
            "replacement cage is not the numbered {parent_label}"
        ))
    })?;
    let body = render_replacement_body_for_parent(&hydrogen, &sites, atom_count)?;
    Ok(format!("{body}{parent_suffix}"))
}

fn render_replacement_body_for_parent(
    hydrogen: &[usize],
    sites: &[(usize, u8, usize, u8, Element)],
    atom_count: usize,
) -> Result<String, NamingFailure> {
    if hydrogen.is_empty()
        && sites.len() == atom_count
        && sites
            .iter()
            .all(|site| site.4 == sites[0].4 && site.3 == standard_bonding_number(site.4))
    {
        // P-27.5.1: an all-hetero cage is a preselected replacement
        // parent. Omit the exhaustive locant set and multiply the single
        // a-prefix over the entire selected fullerene skeleton.
        return Ok(format!(
            "{}{}",
            basic_numerical_term(atom_count).map_err(invalid)?,
            a_prefix(sites[0].4)
        ));
    }
    render_c60_replacement_body(hydrogen, sites)
}

fn render_c60_replacement_body(
    hydrogen: &[usize],
    sites: &[(usize, u8, usize, u8, Element)],
) -> Result<String, NamingFailure> {
    if sites.len() == 1
        && hydrogen.is_empty()
        && sites[0].2 == 1
        && sites[0].3 == standard_bonding_number(sites[0].4)
    {
        return Ok(a_prefix(sites[0].4).into());
    }
    let mut fields = Vec::new();
    if !hydrogen.is_empty() {
        fields.push(
            hydrogen
                .iter()
                .map(|locant| format!("{locant}H"))
                .collect::<Vec<_>>()
                .join(","),
        );
    }
    let mut index = 0;
    while index < sites.len() {
        let end = (index + 1..=sites.len())
            .find(|end| end == &sites.len() || sites[*end].4 != sites[index].4)
            .unwrap_or(sites.len());
        let group = &sites[index..end];
        fields.push(
            group
                .iter()
                .map(|(_, _, locant, bonding, element)| {
                    if *bonding == standard_bonding_number(*element) {
                        locant.to_string()
                    } else {
                        format!("{locant}λ{bonding}")
                    }
                })
                .collect::<Vec<_>>()
                .join(","),
        );
        let multiplier = if group.len() == 1 {
            String::new()
        } else {
            basic_numerical_term(group.len()).map_err(invalid)?
        };
        fields.push(format!("{multiplier}{}", a_prefix(group[0].4)));
        index = end;
    }
    Ok(fields.join("-"))
}

fn unsupported_modified(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-27.4-P-27.6 modified fullerenes".into(),
    }
}

const SIMPLE_CARBON_BRIDGES: &[(&str, usize)] = &[
    ("methano", 1),
    ("ethano", 2),
    ("propano", 3),
    ("butano", 4),
    ("pentano", 5),
    ("hexano", 6),
    ("heptano", 7),
    ("octano", 8),
    ("nonano", 9),
    ("decano", 10),
];

fn p276_simple_bridge_fragment(term: &str) -> Option<P25BridgeFragment> {
    // P-27.6.2 delegates bridge-prefix construction to P-25.4.2.1. Reuse
    // that structure vocabulary for the complete homogeneous heteroatom
    // table and add the generative C1-C10 hydrocarbon path represented here.
    if let Some(fragment) = p25_homogeneous_bridge_fragment(term) {
        return Some(fragment);
    }
    let (count, unsaturated) = if term == "etheno" {
        (2, true)
    } else {
        (
            SIMPLE_CARBON_BRIDGES
                .iter()
                .find_map(|(candidate, count)| (*candidate == term).then_some(*count))?,
            false,
        )
    };
    let atoms = (0..count)
        .map(|_| P25BridgeFragmentAtom {
            atomic_number: 6,
            hydrogens: if unsaturated { 1 } else { 2 },
        })
        .collect::<Vec<_>>();
    let bonds = (0..count.saturating_sub(1))
        .map(|index| P25BridgeFragmentBond {
            atoms: [index, index + 1],
            order: if unsaturated { 2 } else { 1 },
        })
        .collect();
    Some(P25BridgeFragment {
        atoms,
        bonds,
        attachments: vec![
            P25BridgeAttachment { atom: 0, order: 1 },
            P25BridgeAttachment {
                atom: count - 1,
                order: 1,
            },
        ],
    })
}

fn simple_cycloalkane_size(name: &str) -> Option<usize> {
    // P-27.6.3 delegates the organic spiro component to the normal P-24
    // procedure; the source does not impose a C3-C10 lookup-table boundary.
    // P-22.1.1 forms cycloalkanes from the alkane root, including the
    // irregular roots prop- and but-. A basic multiplicative term parser
    // would therefore reject `cyclopropane` and would incorrectly generate
    // `cyclotrine`.
    let root = name.strip_prefix("cyclo")?.strip_suffix("ane")?;
    (3..=ALKANE_STEM_LIMIT).find(|size| alkane_root(*size).as_deref() == Some(root))
}

fn simple_cycloalkane_name(size: usize) -> Result<String, NamingFailure> {
    if size < 3 {
        return Err(invalid(
            "P-27.6.3 saturated monocyclic spiro component needs at least three atoms".into(),
        ));
    }
    // P-22.1.1/P-27.6.3: use the saturated hydrocarbon root, not a
    // multiplicative prefix. This preserves cyclopropane and cyclobutane as
    // well as the systematic long-chain roots.
    Ok(format!(
        "cyclo{}ane",
        alkane_root(size).ok_or_else(|| {
            invalid(format!(
                "P-27.6.3 cycloalkane size exceeds the P-21 alkane-root domain: {size}"
            ))
        })?
    ))
}

const P276_FLUORENE_SPIRO_PREFIX: &str = "2″,7″-dinitrospiro[cyclopropa[";
const P276_FLUORENE_SPIRO_SUFFIX: &str = "-3′,9″-fluorene]";

fn parse_generic_p276_fused_fluorene_spiro(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.6.3/P-24.5.1, official IUPAC Fu-9 example 2: the cyclopropa
    // fusion atom is shared with fluorene C-9. The second component receives
    // double-prime locants, including its 2,7-dinitro substituents.
    let body = name
        .strip_prefix(P276_FLUORENE_SPIRO_PREFIX)
        .and_then(|body| body.strip_suffix(P276_FLUORENE_SPIRO_SUFFIX))
        .ok_or_else(|| unsupported_modified(name))?;
    let (descriptor, atom_count, parent_bonds) =
        if let Some(descriptor) = body.strip_suffix("](C60-Ih)[5,6]fullerene") {
            (descriptor, 60, C60_BONDS)
        } else if let Some(descriptor) = body.strip_suffix("](C70-D5h(6))[5,6]fullerene") {
            (descriptor, 70, C70_BONDS)
        } else {
            return Err(unsupported_modified(name));
        };
    let (left, right) = parse_fullerene_pair(descriptor)?;
    let graph = p276_fused_fluorene_spiro_graph(atom_count, parent_bonds, [left, right])?;
    let canonical_name = name_generic_p276_fused_fluorene_spiro(&graph)?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.6.3 fluorene spiro name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions(name),
    })
}

fn p276_fused_fluorene_spiro_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    pair: [usize; 2],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph =
        p276_three_member_fusion_graph(atom_count, parent_bonds, 6, &[(pair[0], pair[1])])?;
    let mut fluorene = p25_component_graph("fluorene").map_err(invalid)?;
    let spiro = fluorene
        .atoms
        .iter()
        .find(|atom| {
            atom.atomic_number == 6
                && atom.implicit_hydrogens == 2
                && graph_neighbors(&fluorene, &atom.id).len() == 2
        })
        .map(|atom| atom.id.clone())
        .ok_or_else(|| invalid("P-25 fluorene component lacks its unique C-9 methylene".into()))?;
    if spiro != "a1" {
        return Err(invalid(
            "P-25 fluorene component numbering no longer maps its unique methylene to C-9".into(),
        ));
    }
    graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == "fusion1")
        .expect("P-27.6.3 cyclopropa graph contains its apex")
        .implicit_hydrogens = 0;
    for target in ["a4", "a11"] {
        fluorene
            .atoms
            .iter_mut()
            .find(|atom| atom.id == target)
            .expect("P-25 fluorene graph retains source locants 2 and 7")
            .implicit_hydrogens = 0;
    }
    let mapped = |id: &str| {
        if id == spiro {
            "fusion1".to_owned()
        } else {
            format!("fluorene-{id}")
        }
    };
    for atom in &fluorene.atoms {
        if atom.id == spiro {
            continue;
        }
        let mut inserted = atom.clone();
        inserted.id = mapped(&atom.id);
        graph.atoms.push(inserted);
    }
    for bond in &fluorene.bonds {
        graph.bonds.push(BondV1 {
            id: format!("fluorene-{}", bond.id),
            atoms: [mapped(&bond.atoms[0]), mapped(&bond.atoms[1])],
            kind: bond.kind,
            dative_direction: bond.dative_direction.clone(),
        });
    }
    for (locant, target) in [(2, "a4"), (7, "a11")] {
        let nitrogen = format!("nitro-{locant}-n");
        let oxygen_single = format!("nitro-{locant}-o-minus");
        let oxygen_double = format!("nitro-{locant}-o");
        push_atom(&mut graph, &nitrogen, 7, 0);
        push_atom(&mut graph, &oxygen_single, 8, 0);
        push_atom(&mut graph, &oxygen_double, 8, 0);
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == nitrogen)
            .expect("inserted nitro nitrogen remains in graph")
            .formal_charge = 1;
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == oxygen_single)
            .expect("inserted nitro oxygen remains in graph")
            .formal_charge = -1;
        add_single_bond(&mut graph, &format!("fluorene-{target}"), &nitrogen)?;
        add_single_bond(&mut graph, &nitrogen, &oxygen_single)?;
        add_single_bond(&mut graph, &nitrogen, &oxygen_double)?;
        set_bond_kind(&mut graph, &nitrogen, &oxygen_double, BondKind::Double)?;
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn name_generic_p276_fused_fluorene_spiro(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    // P-27.6.3/P-24.5.1: strip and validate both nitro groups, reconstruct
    // the fluorene component with its unique C-9 spiro atom and C-2/C-7
    // substitution sites, then recover the numbered fullerene parent.
    let core = p276_three_core(graph);
    let parent_atoms = core.len();
    let (parent_bonds, parent_suffix) = match parent_atoms {
        60 => (C60_BONDS, "(C60-Ih)[5,6]fullerene"),
        70 => (C70_BONDS, "(C70-D5h(6))[5,6]fullerene"),
        _ => {
            return Err(unsupported_modified(
                "P-27.6.3 fluorene spiro route does not leave a C60 or C70 cage",
            ));
        }
    };
    let indices = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let nitro_nitrogens = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            (atom.atomic_number == 7 && atom.formal_charge == 1 && atom.implicit_hydrogens == 0)
                .then_some(index)
        })
        .collect::<Vec<_>>();
    if nitro_nitrogens.len() != 2 {
        return Err(unsupported_modified(
            "P-27.6.3 Fu-9 fluorene route requires two nitro groups",
        ));
    }
    let mut nitro_atoms = HashSet::new();
    let mut nitro_targets = Vec::new();
    for nitrogen in nitro_nitrogens {
        let nitrogen_id = &graph.atoms[nitrogen].id;
        let neighbors = graph_neighbors(graph, nitrogen_id)
            .into_iter()
            .map(|id| indices[id.as_str()])
            .collect::<Vec<_>>();
        let oxygens = neighbors
            .iter()
            .copied()
            .filter(|index| graph.atoms[*index].atomic_number == 8)
            .collect::<Vec<_>>();
        let carbons = neighbors
            .iter()
            .copied()
            .filter(|index| graph.atoms[*index].atomic_number == 6)
            .collect::<Vec<_>>();
        if oxygens.len() != 2
            || carbons.len() != 1
            || oxygens
                .iter()
                .filter(|index| graph.atoms[**index].formal_charge == -1)
                .count()
                != 1
            || oxygens
                .iter()
                .filter(|index| graph.atoms[**index].formal_charge == 0)
                .count()
                != 1
        {
            return Err(unsupported_modified(
                "P-27.6.3 fluorene substituents are not neutral nitro groups",
            ));
        }
        let charged = oxygens
            .iter()
            .copied()
            .find(|index| graph.atoms[*index].formal_charge == -1)
            .expect("validated nitro has charged oxygen");
        let neutral = oxygens
            .iter()
            .copied()
            .find(|index| graph.atoms[*index].formal_charge == 0)
            .expect("validated nitro has neutral oxygen");
        if p276_bond_kind(graph, nitrogen_id, &graph.atoms[charged].id) != Some(BondKind::Single)
            || p276_bond_kind(graph, nitrogen_id, &graph.atoms[neutral].id)
                != Some(BondKind::Double)
            || p276_bond_kind(graph, nitrogen_id, &graph.atoms[carbons[0]].id)
                != Some(BondKind::Single)
        {
            return Err(unsupported_modified(
                "P-27.6.3 fluorene nitro bond orders do not match Fu-9",
            ));
        }
        nitro_atoms.extend([nitrogen, charged, neutral]);
        nitro_targets.push(carbons[0]);
    }
    let organic = (0..graph.atoms.len())
        .filter(|index| !core.contains(index) && !nitro_atoms.contains(index))
        .collect::<HashSet<_>>();
    if organic.len() != 13
        || organic
            .iter()
            .any(|index| graph.atoms[*index].atomic_number != 6)
    {
        return Err(unsupported_modified(
            "P-27.6.3 fluorene spiro component must contain thirteen carbons",
        ));
    }
    let core_neighbors = |index: usize| {
        graph_neighbors(graph, &graph.atoms[index].id)
            .into_iter()
            .map(|id| indices[id.as_str()])
            .filter(|neighbor| core.contains(neighbor))
            .collect::<Vec<_>>()
    };
    let apices = organic
        .iter()
        .copied()
        .filter(|index| {
            graph.atoms[*index].implicit_hydrogens == 0 && core_neighbors(*index).len() == 2
        })
        .collect::<Vec<_>>();
    if apices.len() != 1 {
        return Err(unsupported_modified(
            "P-27.6.3 fluorene spiro graph lacks one organic cyclopropa apex",
        ));
    }
    let apex = apices[0];
    let mut component = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: organic
            .iter()
            .map(|index| graph.atoms[*index].clone())
            .collect(),
        bonds: graph
            .bonds
            .iter()
            .filter(|bond| {
                organic.contains(&indices[bond.atoms[0].as_str()])
                    && organic.contains(&indices[bond.atoms[1].as_str()])
            })
            .cloned()
            .collect(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "fluorene-spiro-component".into(),
            atoms: organic
                .iter()
                .map(|index| graph.atoms[*index].id.clone())
                .collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    component
        .atoms
        .iter_mut()
        .find(|atom| atom.id == graph.atoms[apex].id)
        .expect("fluorene component contains its spiro atom")
        .implicit_hydrogens = 2;
    for target in &nitro_targets {
        component
            .atoms
            .iter_mut()
            .find(|atom| atom.id == graph.atoms[*target].id)
            .expect("fluorene component contains each nitro attachment")
            .implicit_hydrogens = 1;
    }
    component.validate().map_err(invalid)?;
    let canonical_fluorene = p25_component_graph("fluorene").map_err(invalid)?;
    let canonical_indices = canonical_fluorene
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let component_indices = component
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let actual_apex = component_indices[graph.atoms[apex].id.as_str()];
    let actual_targets = nitro_targets
        .iter()
        .map(|index| component_indices[graph.atoms[*index].id.as_str()])
        .collect::<HashSet<_>>();
    let fluorene_mapping_exists = isomorphism_assignments(&canonical_fluorene, &component)
        .map_err(invalid)?
        .into_iter()
        .any(|mapping| {
            mapping[canonical_indices["a1"]] == actual_apex
                && [canonical_indices["a4"], canonical_indices["a11"]]
                    .into_iter()
                    .map(|index| mapping[index])
                    .collect::<HashSet<_>>()
                    == actual_targets
        });
    if !fluorene_mapping_exists {
        return Err(unsupported_modified(
            "P-27.6.3 spiro/nitro sites are not fluorene 9 and 2,7",
        ));
    }

    let endpoints = core_neighbors(apex);
    let added = (0..graph.atoms.len())
        .filter(|index| !core.contains(index))
        .collect::<HashSet<_>>();
    let mut recovered = graph.clone();
    let removed = added
        .iter()
        .map(|index| graph.atoms[*index].id.as_str())
        .collect::<Vec<_>>();
    remove_atoms(&mut recovered, &removed)?;
    let base = fullerene_graph(parent_atoms, parent_bonds, false)?;
    let recovered_indices = recovered
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let actual_endpoints = endpoints
        .iter()
        .map(|index| recovered_indices[graph.atoms[*index].id.as_str()])
        .collect::<Vec<_>>();
    let mut candidates = Vec::new();
    for mapping in fullerene_parent_assignments(parent_atoms, &base, &recovered)? {
        let mut pair = actual_endpoints
            .iter()
            .map(|endpoint| {
                mapping
                    .iter()
                    .position(|actual| actual == endpoint)
                    .expect("fullerene assignment contains fluorene-spiro endpoint")
                    + 1
            })
            .collect::<Vec<_>>();
        pair.sort_unstable();
        let candidate =
            p276_fused_fluorene_spiro_graph(parent_atoms, parent_bonds, [pair[0], pair[1]])?;
        if fullerene_graphs_exact_match(&candidate, graph)? {
            candidates.push([pair[0], pair[1]]);
        }
    }
    candidates.sort();
    candidates.dedup();
    let pair = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified("P-27.6.3 fluorene spiro parent numbering was not recoverable")
    })?;
    Ok(format!(
        "{P276_FLUORENE_SPIRO_PREFIX}{},{}]{parent_suffix}{P276_FLUORENE_SPIRO_SUFFIX}",
        pair[0], pair[1]
    ))
}

const P276_CYCLOBUTA_MIXED_DISPIRO_PREFIX: &str = "dispiro[cyclopropane-1,3″-cyclobuta[";
const P276_CYCLOBUTA_MIXED_DISPIRO_SUFFIX: &str = "-4″,2‴-[1,3]dioxane]";

fn parse_generic_p276_fused_cyclobuta_mixed_dispiro(
    name: &str,
) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.6.3/P-24.6, official IUPAC Fu-9 example 3: the two atoms supplied
    // by a cyclobuta fusion become distinct spiro centers, one shared with
    // cyclopropane and the other with [1,3]dioxane.
    let body = name
        .strip_prefix(P276_CYCLOBUTA_MIXED_DISPIRO_PREFIX)
        .and_then(|body| body.strip_suffix(P276_CYCLOBUTA_MIXED_DISPIRO_SUFFIX))
        .ok_or_else(|| unsupported_modified(name))?;
    let (descriptor, atom_count, parent_bonds) =
        if let Some(descriptor) = body.strip_suffix("](C60-Ih)[5,6]fullerene") {
            (descriptor, 60, C60_BONDS)
        } else if let Some(descriptor) = body.strip_suffix("](C70-D5h(6))[5,6]fullerene") {
            (descriptor, 70, C70_BONDS)
        } else {
            return Err(unsupported_modified(name));
        };
    let (left, right) = parse_fullerene_pair(descriptor)?;
    let graph = p276_fused_cyclobuta_mixed_dispiro_graph(atom_count, parent_bonds, [left, right])?;
    let canonical_name = name_generic_p276_fused_cyclobuta_mixed_dispiro(&graph)?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.6.3 cyclobuta mixed-dispiro name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions(name),
    })
}

fn p276_fused_cyclobuta_mixed_dispiro_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    mut pair: [usize; 2],
) -> Result<ChemicalGraphV1, NamingFailure> {
    pair.sort_unstable();
    if pair[0] == 0
        || pair[1] > atom_count
        || !parent_bonds.iter().any(|(left, right, _)| {
            (*left == pair[0] && *right == pair[1]) || (*left == pair[1] && *right == pair[0])
        })
    {
        return Err(invalid(
            "P-27.6.3 cyclobuta fusion locants must denote an adjacent fullerene bond".into(),
        ));
    }
    let mut graph = fullerene_graph(atom_count, parent_bonds, false)?;
    let cyclopropane_center = "cyclobuta-3";
    let dioxane_center = "cyclobuta-4";
    for id in [cyclopropane_center, dioxane_center] {
        push_atom(&mut graph, id, 6, 0);
    }
    // Fu-9 example 3 numbers cyclobuta atom 3 beside the higher fullerene
    // fusion locant and atom 4 beside the lower locant.
    add_path(
        &mut graph,
        &[
            &format!("a{}", pair[1]),
            cyclopropane_center,
            dioxane_center,
            &format!("a{}", pair[0]),
        ],
    )?;
    for id in ["terminal-cyclopropane-2", "terminal-cyclopropane-3"] {
        push_atom(&mut graph, id, 6, 2);
    }
    add_path(
        &mut graph,
        &[
            cyclopropane_center,
            "terminal-cyclopropane-2",
            "terminal-cyclopropane-3",
            cyclopropane_center,
        ],
    )?;
    for (id, atomic_number) in [
        ("terminal-dioxane-1", 8),
        ("terminal-dioxane-3", 8),
        ("terminal-dioxane-4", 6),
        ("terminal-dioxane-5", 6),
        ("terminal-dioxane-6", 6),
    ] {
        push_atom(
            &mut graph,
            id,
            atomic_number,
            if atomic_number == 6 { 2 } else { 0 },
        );
    }
    add_path(
        &mut graph,
        &[
            dioxane_center,
            "terminal-dioxane-3",
            "terminal-dioxane-4",
            "terminal-dioxane-5",
            "terminal-dioxane-6",
            "terminal-dioxane-1",
            dioxane_center,
        ],
    )?;
    let excluded = vec![
        format!("a{}", pair[0]),
        format!("a{}", pair[1]),
        cyclopropane_center.into(),
        dioxane_center.into(),
        "terminal-cyclopropane-2".into(),
        "terminal-cyclopropane-3".into(),
        "terminal-dioxane-1".into(),
        "terminal-dioxane-3".into(),
        "terminal-dioxane-4".into(),
        "terminal-dioxane-5".into(),
        "terminal-dioxane-6".into(),
    ];
    let forbidden = vec![[format!("a{}", pair[0]), format!("a{}", pair[1])]];
    assign_kekule_matching_avoiding(&mut graph, &excluded, &forbidden)?;
    for id in [cyclopropane_center, dioxane_center] {
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == id)
            .expect("P-27.6.3 cyclobuta spiro atom remains in graph")
            .implicit_hydrogens = 0;
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn name_generic_p276_fused_cyclobuta_mixed_dispiro(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    // P-27.6.3/P-24.6: recognize the cyclopropane and 1,3-dioxane terminal
    // cycles separately, retain their association with cyclobuta locants 3
    // and 4, and choose fullerene locants only after exact reconstruction.
    let core = p276_three_core(graph);
    let parent_atoms = core.len();
    let (parent_bonds, parent_suffix) = match parent_atoms {
        60 => (C60_BONDS, "(C60-Ih)[5,6]fullerene"),
        70 => (C70_BONDS, "(C70-D5h(6))[5,6]fullerene"),
        _ => {
            return Err(unsupported_modified(
                "P-27.6.3 cyclobuta mixed-dispiro route does not leave C60/C70",
            ));
        }
    };
    let added = (0..graph.atoms.len())
        .filter(|index| !core.contains(index))
        .collect::<HashSet<_>>();
    if added.len() != 9 {
        return Err(unsupported_modified(
            "P-27.6.3 cyclobuta mixed-dispiro graph requires nine noncage atoms",
        ));
    }
    let indices = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let added_neighbors = |index: usize| {
        graph_neighbors(graph, &graph.atoms[index].id)
            .into_iter()
            .map(|id| indices[id.as_str()])
            .filter(|neighbor| added.contains(neighbor))
            .collect::<Vec<_>>()
    };
    let core_neighbors = |index: usize| {
        graph_neighbors(graph, &graph.atoms[index].id)
            .into_iter()
            .map(|id| indices[id.as_str()])
            .filter(|neighbor| core.contains(neighbor))
            .collect::<Vec<_>>()
    };
    let centers = added
        .iter()
        .copied()
        .filter(|index| {
            let atom = &graph.atoms[*index];
            atom.atomic_number == 6
                && atom.implicit_hydrogens == 0
                && core_neighbors(*index).len() == 1
                && added_neighbors(*index).len() == 3
        })
        .collect::<Vec<_>>();
    if centers.len() != 2
        || p276_bond_kind(
            graph,
            &graph.atoms[centers[0]].id,
            &graph.atoms[centers[1]].id,
        ) != Some(BondKind::Single)
    {
        return Err(unsupported_modified(
            "P-27.6.3 mixed-dispiro graph lacks the two adjacent cyclobuta spiro atoms",
        ));
    }

    let terminal_for = |center: usize| {
        let other = centers
            .iter()
            .copied()
            .find(|candidate| *candidate != center)
            .expect("mixed dispiro has two centers");
        let mut reached = HashSet::from([center]);
        let mut stack = added_neighbors(center)
            .into_iter()
            .filter(|neighbor| *neighbor != other)
            .collect::<Vec<_>>();
        while let Some(index) = stack.pop() {
            if !reached.insert(index) {
                continue;
            }
            stack.extend(
                added_neighbors(index)
                    .into_iter()
                    .filter(|neighbor| *neighbor != other && !reached.contains(neighbor)),
            );
        }
        reached
    };
    let terminals = centers
        .iter()
        .copied()
        .map(|center| (center, terminal_for(center)))
        .collect::<Vec<_>>();
    let classify_terminal = |center: usize, atoms: &HashSet<usize>| -> Option<&'static str> {
        let edges = graph
            .bonds
            .iter()
            .filter(|bond| {
                atoms.contains(&indices[bond.atoms[0].as_str()])
                    && atoms.contains(&indices[bond.atoms[1].as_str()])
            })
            .collect::<Vec<_>>();
        if edges.len() != atoms.len() || edges.iter().any(|bond| bond.kind != BondKind::Single) {
            return None;
        }
        let mut inventory = atoms
            .iter()
            .copied()
            .filter(|index| *index != center)
            .map(|index| {
                (
                    graph.atoms[index].atomic_number,
                    graph.atoms[index].implicit_hydrogens,
                )
            })
            .collect::<Vec<_>>();
        inventory.sort_unstable();
        if atoms.len() == 3 && inventory == vec![(6, 2), (6, 2)] {
            return Some("cyclopropane");
        }
        if atoms.len() == 6 && inventory == vec![(6, 2), (6, 2), (6, 2), (8, 0), (8, 0)] {
            let oxygen_neighbors = added_neighbors(center)
                .into_iter()
                .filter(|index| atoms.contains(index) && graph.atoms[*index].atomic_number == 8)
                .count();
            if oxygen_neighbors == 2 {
                return Some("[1,3]dioxane");
            }
        }
        None
    };
    let cyclopropane_center = terminals.iter().find_map(|(center, atoms)| {
        (classify_terminal(*center, atoms) == Some("cyclopropane")).then_some(*center)
    });
    let dioxane_center = terminals.iter().find_map(|(center, atoms)| {
        (classify_terminal(*center, atoms) == Some("[1,3]dioxane")).then_some(*center)
    });
    let (Some(cyclopropane_center), Some(dioxane_center)) = (cyclopropane_center, dioxane_center)
    else {
        return Err(unsupported_modified(
            "P-27.6.3 mixed-dispiro terminal rings are not cyclopropane and 1,3-dioxane",
        ));
    };

    let cyclopropane_endpoint = core_neighbors(cyclopropane_center)[0];
    let dioxane_endpoint = core_neighbors(dioxane_center)[0];
    let mut recovered = graph.clone();
    let removed = added
        .iter()
        .map(|index| graph.atoms[*index].id.as_str())
        .collect::<Vec<_>>();
    remove_atoms(&mut recovered, &removed)?;
    let base = fullerene_graph(parent_atoms, parent_bonds, false)?;
    let recovered_indices = recovered
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let actual_cyclopropane = recovered_indices[graph.atoms[cyclopropane_endpoint].id.as_str()];
    let actual_dioxane = recovered_indices[graph.atoms[dioxane_endpoint].id.as_str()];
    let mut candidates = Vec::new();
    for mapping in fullerene_parent_assignments(parent_atoms, &base, &recovered)? {
        let cyclopropane_locant = mapping
            .iter()
            .position(|actual| *actual == actual_cyclopropane)
            .expect("fullerene assignment contains cyclopropane-side endpoint")
            + 1;
        let dioxane_locant = mapping
            .iter()
            .position(|actual| *actual == actual_dioxane)
            .expect("fullerene assignment contains dioxane-side endpoint")
            + 1;
        let mut pair = [cyclopropane_locant, dioxane_locant];
        pair.sort_unstable();
        // The builder assigns cyclobuta locant 3 to the higher fullerene
        // endpoint and locant 4 to the lower one, as in Fu-9 example 3.
        if cyclopropane_locant != pair[1] || dioxane_locant != pair[0] {
            continue;
        }
        let candidate = p276_fused_cyclobuta_mixed_dispiro_graph(parent_atoms, parent_bonds, pair)?;
        if fullerene_graphs_exact_match(&candidate, graph)? {
            candidates.push(pair);
        }
    }
    candidates.sort();
    candidates.dedup();
    let pair = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified("P-27.6.3 mixed-dispiro parent numbering was not recoverable")
    })?;
    Ok(format!(
        "{P276_CYCLOBUTA_MIXED_DISPIRO_PREFIX}{},{}]{parent_suffix}{P276_CYCLOBUTA_MIXED_DISPIRO_SUFFIX}",
        pair[0], pair[1]
    ))
}

fn parse_generic_p276_fused_dicyclopropa_dispiro(
    name: &str,
) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.6.3/P-24.6, corroborated by official IUPAC Fu-9 example 4:
    // two organic cyclopropa fusion atoms may each be shared with an
    // identical saturated terminal component. Prime domains advance across
    // the first terminal, both fused organic components, and the last
    // terminal: 1, 3″, 3‴, 1⁗.
    let body = name
        .strip_prefix("dispiro[")
        .and_then(|body| body.strip_suffix(']'))
        .ok_or_else(|| unsupported_modified(name))?;
    let (first_ring, remainder) = body
        .split_once("-1,3″-dicyclopropa[")
        .ok_or_else(|| unsupported_modified(name))?;
    let (fusion, last_ring) = remainder
        .split_once("-3‴,1⁗-")
        .ok_or_else(|| unsupported_modified(name))?;
    if first_ring != last_ring {
        return Err(unsupported_modified(
            "P-27.6.3 dicyclopropa dispiro route currently requires identical terminal rings",
        ));
    }
    let ring_size =
        simple_cycloalkane_size(first_ring).ok_or_else(|| unsupported_modified(name))?;
    let (descriptor, atom_count, parent_bonds) =
        if let Some(descriptor) = fusion.strip_suffix("](C60-Ih)[5,6]fullerene") {
            (descriptor, 60, C60_BONDS)
        } else if let Some(descriptor) = fusion.strip_suffix("](C70-D5h(6))[5,6]fullerene") {
            (descriptor, 70, C70_BONDS)
        } else {
            return Err(unsupported_modified(name));
        };
    let pairs = descriptor
        .split(':')
        .map(parse_fullerene_pair)
        .map(|pair| pair.map(|(left, right)| [left, right]))
        .collect::<Result<Vec<_>, _>>()?;
    if pairs.len() != 2 {
        return Err(invalid(
            "P-27.6.3 dicyclopropa dispiro system requires two fusion pairs".into(),
        ));
    }
    let graph = p276_fused_dicyclopropa_dispiro_graph(
        atom_count,
        parent_bonds,
        [pairs[0], pairs[1]],
        ring_size,
    )?;
    let canonical_name = name_generic_p276_fused_dicyclopropa_dispiro(&graph)?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.6.3 fused dicyclopropa dispiro name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions(name),
    })
}

fn p276_fused_dicyclopropa_dispiro_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    mut pairs: [[usize; 2]; 2],
    ring_size: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if ring_size < 3 {
        return Err(invalid(
            "P-27.6.3 dispiro terminal rings must contain at least three atoms".into(),
        ));
    }
    for pair in &mut pairs {
        pair.sort_unstable();
    }
    pairs.sort();
    let mut graph = p276_three_member_fusion_graph(
        atom_count,
        parent_bonds,
        6,
        &pairs
            .iter()
            .map(|pair| (pair[0], pair[1]))
            .collect::<Vec<_>>(),
    )?;
    for fusion_index in 1..=2 {
        let apex = format!("fusion{fusion_index}");
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == apex)
            .expect("P-27.6.3 dicyclopropa parent contains both apices")
            .implicit_hydrogens = 0;
        let ring = (1..ring_size)
            .map(|index| format!("dispiro-{fusion_index}-ring-{index}"))
            .collect::<Vec<_>>();
        for id in &ring {
            push_atom(&mut graph, id, 6, 2);
        }
        let mut cycle = Vec::with_capacity(ring_size + 1);
        cycle.push(apex.as_str());
        cycle.extend(ring.iter().map(String::as_str));
        cycle.push(apex.as_str());
        add_path(&mut graph, &cycle)?;
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn name_generic_p276_fused_dicyclopropa_dispiro(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    // P-27.6.3/P-24.6: identify two independent organic fusion/spiro atoms,
    // verify two identical saturated terminal cycles, and compare the pair
    // of fusion locants only after exact C60/C70 graph reconstruction.
    let core = p276_three_core(graph);
    let parent_atoms = core.len();
    let (parent_bonds, parent_suffix) = match parent_atoms {
        60 => (C60_BONDS, "(C60-Ih)[5,6]fullerene"),
        70 => (C70_BONDS, "(C70-D5h(6))[5,6]fullerene"),
        _ => {
            return Err(unsupported_modified(
                "P-27.6.3 fused dispiro route does not leave a C60 or C70 cage",
            ));
        }
    };
    let added = (0..graph.atoms.len())
        .filter(|index| !core.contains(index))
        .collect::<HashSet<_>>();
    let indices = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let added_neighbors = |index: usize| {
        graph_neighbors(graph, &graph.atoms[index].id)
            .into_iter()
            .map(|id| indices[id.as_str()])
            .filter(|neighbor| added.contains(neighbor))
            .collect::<Vec<_>>()
    };
    let core_neighbors = |index: usize| {
        graph_neighbors(graph, &graph.atoms[index].id)
            .into_iter()
            .map(|id| indices[id.as_str()])
            .filter(|neighbor| core.contains(neighbor))
            .collect::<Vec<_>>()
    };
    let mut apices = added
        .iter()
        .copied()
        .filter(|index| {
            let atom = &graph.atoms[*index];
            atom.atomic_number == 6
                && atom.implicit_hydrogens == 0
                && core_neighbors(*index).len() == 2
                && added_neighbors(*index).len() == 2
        })
        .collect::<Vec<_>>();
    if apices.len() != 2 {
        return Err(unsupported_modified(
            "P-27.6.3 fused dispiro graph must have two organic cyclopropa spiro atoms",
        ));
    }
    apices.sort_unstable();
    let mut terminal_sizes = Vec::new();
    let mut terminal_atoms = HashSet::new();
    for apex in &apices {
        let mut reached = HashSet::from([*apex]);
        let mut stack = added_neighbors(*apex);
        while let Some(index) = stack.pop() {
            if apices.contains(&index) && index != *apex {
                return Err(unsupported_modified(
                    "P-27.6.3 terminal spiro cycles must remain independent",
                ));
            }
            if !reached.insert(index) {
                continue;
            }
            stack.extend(
                added_neighbors(index)
                    .into_iter()
                    .filter(|neighbor| !reached.contains(neighbor)),
            );
        }
        let ring_size = reached.len();
        if ring_size < 3
            || reached
                .iter()
                .copied()
                .filter(|index| *index != *apex)
                .any(|index| {
                    let atom = &graph.atoms[index];
                    atom.atomic_number != 6
                        || atom.implicit_hydrogens != 2
                        || core_neighbors(index).len() != 0
                        || added_neighbors(index).len() != 2
                })
        {
            return Err(unsupported_modified(
                "P-27.6.3 dispiro terminal component is not a supported saturated carbon ring",
            ));
        }
        let edges = graph
            .bonds
            .iter()
            .filter(|bond| {
                reached.contains(&indices[bond.atoms[0].as_str()])
                    && reached.contains(&indices[bond.atoms[1].as_str()])
            })
            .collect::<Vec<_>>();
        if edges.len() != ring_size || edges.iter().any(|bond| bond.kind != BondKind::Single) {
            return Err(unsupported_modified(
                "P-27.6.3 dispiro terminal component is not one saturated cycle",
            ));
        }
        terminal_sizes.push(ring_size);
        terminal_atoms.extend(reached.into_iter().filter(|index| *index != *apex));
    }
    if terminal_sizes[0] != terminal_sizes[1] || terminal_atoms.len() + apices.len() != added.len()
    {
        return Err(unsupported_modified(
            "P-27.6.3 dispiro route requires two identical complete terminal rings",
        ));
    }
    let ring_size = terminal_sizes[0];

    let actual_pairs = apices
        .iter()
        .map(|apex| core_neighbors(*apex))
        .collect::<Vec<_>>();
    let mut recovered = graph.clone();
    let removed = added
        .iter()
        .map(|index| graph.atoms[*index].id.as_str())
        .collect::<Vec<_>>();
    remove_atoms(&mut recovered, &removed)?;
    let base = fullerene_graph(parent_atoms, parent_bonds, false)?;
    let recovered_indices = recovered
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let actual_pairs = actual_pairs
        .iter()
        .map(|pair| {
            pair.iter()
                .map(|index| recovered_indices[graph.atoms[*index].id.as_str()])
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut candidates = Vec::new();
    for mapping in fullerene_parent_assignments(parent_atoms, &base, &recovered)? {
        let mut pairs = actual_pairs
            .iter()
            .map(|endpoints| {
                let mut pair = endpoints
                    .iter()
                    .map(|endpoint| {
                        mapping
                            .iter()
                            .position(|actual| actual == endpoint)
                            .expect("fullerene assignment contains dispiro endpoint")
                            + 1
                    })
                    .collect::<Vec<_>>();
                pair.sort_unstable();
                [pair[0], pair[1]]
            })
            .collect::<Vec<_>>();
        pairs.sort();
        let candidate = p276_fused_dicyclopropa_dispiro_graph(
            parent_atoms,
            parent_bonds,
            [pairs[0], pairs[1]],
            ring_size,
        )?;
        if fullerene_graphs_exact_match(&candidate, graph)? {
            candidates.push([pairs[0], pairs[1]]);
        }
    }
    candidates.sort();
    candidates.dedup();
    let pairs = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified("P-27.6.3 fused dispiro parent numbering was not recoverable")
    })?;
    let ring_name = simple_cycloalkane_name(ring_size)?;
    Ok(format!(
        "dispiro[{ring_name}-1,3″-dicyclopropa[{},{}:{},{}]{parent_suffix}-3‴,1⁗-{ring_name}]",
        pairs[0][0], pairs[0][1], pairs[1][0], pairs[1][1]
    ))
}

fn parse_generic_p276_fused_cyclopropa_spiro(
    name: &str,
) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.6.3, PDF pp. 287-288, joined to P-24.5.1: a fullerene fused to an
    // organic ring may form a spiro system at an atom supplied by that ring.
    // The fullerene cage itself is never used as the spiro atom. The second
    // component's locants are primed, while the cyclopropa fusion's own
    // organic locant already carries a prime relative to the fullerene.
    let body = name
        .strip_prefix("spiro[")
        .and_then(|body| body.strip_suffix(']'))
        .ok_or_else(|| unsupported_modified(name))?;
    let (ring_name, fusion, second_component_is_fused) =
        if let Some((ring, fusion)) = body.split_once("-1,3″-cyclopropa[") {
            (ring, fusion, true)
        } else if let Some((fusion, ring)) = body.split_once("-3′,1″-cyclopropane") {
            let fusion = fusion
                .strip_prefix("cyclopropa[")
                .ok_or_else(|| unsupported_modified(name))?;
            if !ring.is_empty() {
                return Err(unsupported_modified(name));
            }
            ("cyclopropane", fusion, false)
        } else {
            return Err(unsupported_modified(name));
        };
    let ring_size = simple_cycloalkane_size(ring_name).ok_or_else(|| unsupported_modified(name))?;
    if (ring_size == 3) == second_component_is_fused {
        return Err(invalid(
            "P-24.5.1 cyclopropane/fused-cyclopropa component order is noncanonical".into(),
        ));
    }
    let (descriptor, atom_count, parent_bonds) =
        if let Some(descriptor) = fusion.strip_suffix("](C60-Ih)[5,6]fullerene") {
            (descriptor, 60, C60_BONDS)
        } else if let Some(descriptor) = fusion.strip_suffix("](C70-D5h(6))[5,6]fullerene") {
            (descriptor, 70, C70_BONDS)
        } else {
            return Err(unsupported_modified(name));
        };
    let (left, right) = parse_fullerene_pair(descriptor)?;
    let graph =
        p276_fused_cyclopropa_spiro_graph(atom_count, parent_bonds, [left, right], ring_size)?;
    let canonical_name = name_generic_p276_fused_cyclopropa_spiro(&graph)?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.6.3 fused-ring spiro name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions(name),
    })
}

fn p276_fused_cyclopropa_spiro_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    pair: [usize; 2],
    ring_size: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if ring_size < 3 {
        return Err(invalid(
            "P-27.6.3 saturated spiro component must contain at least three atoms".into(),
        ));
    }
    let mut graph =
        p276_three_member_fusion_graph(atom_count, parent_bonds, 6, &[(pair[0], pair[1])])?;
    let apex = "fusion1";
    graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == apex)
        .expect("P-27.6.3 cyclopropa fusion contains its added atom")
        .implicit_hydrogens = 0;
    let ring = (1..ring_size)
        .map(|index| format!("fused-spiro-ring-{index}"))
        .collect::<Vec<_>>();
    for id in &ring {
        push_atom(&mut graph, id, 6, 2);
    }
    let mut cycle = Vec::with_capacity(ring_size + 1);
    cycle.push(apex);
    cycle.extend(ring.iter().map(String::as_str));
    cycle.push(apex);
    add_path(&mut graph, &cycle)?;
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn name_generic_p276_fused_cyclopropa_spiro(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    // P-27.6.3/P-24.5.1: identify a noncage tetracoordinate carbon that is
    // simultaneously the cyclopropa apex and the sole atom shared with a
    // saturated monocycle. Remove the complete organic remainder, recover all
    // numbered-parent symmetries, and require exact graph reconstruction.
    let core = p276_three_core(graph);
    let parent_atoms = core.len();
    let (parent_bonds, parent_suffix) = match parent_atoms {
        60 => (C60_BONDS, "(C60-Ih)[5,6]fullerene"),
        70 => (C70_BONDS, "(C70-D5h(6))[5,6]fullerene"),
        _ => {
            return Err(unsupported_modified(
                "P-27.6.3 fused-ring spiro route does not leave a C60 or C70 cage",
            ));
        }
    };
    let added = (0..graph.atoms.len())
        .filter(|index| !core.contains(index))
        .collect::<HashSet<_>>();
    let ring_size = added.len();
    if ring_size < 3 {
        return Err(unsupported_modified(
            "P-27.6.3 fused-ring spiro route requires a saturated monocyclic second component",
        ));
    }
    let indices = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let added_neighbors = |index: usize| {
        graph_neighbors(graph, &graph.atoms[index].id)
            .into_iter()
            .map(|id| indices[id.as_str()])
            .filter(|neighbor| added.contains(neighbor))
            .collect::<Vec<_>>()
    };
    let core_neighbors = |index: usize| {
        graph_neighbors(graph, &graph.atoms[index].id)
            .into_iter()
            .map(|id| indices[id.as_str()])
            .filter(|neighbor| core.contains(neighbor))
            .collect::<Vec<_>>()
    };
    let apices = added
        .iter()
        .copied()
        .filter(|index| {
            let atom = &graph.atoms[*index];
            atom.atomic_number == 6
                && atom.implicit_hydrogens == 0
                && core_neighbors(*index).len() == 2
                && added_neighbors(*index).len() == 2
        })
        .collect::<Vec<_>>();
    if apices.len() != 1 {
        return Err(unsupported_modified(
            "P-27.6.3 fused-ring spiro graph must have one noncage cyclopropa spiro atom",
        ));
    }
    let apex = apices[0];
    for index in added.iter().copied().filter(|index| *index != apex) {
        let atom = &graph.atoms[index];
        if atom.atomic_number != 6
            || atom.implicit_hydrogens != 2
            || core_neighbors(index).len() != 0
            || added_neighbors(index).len() != 2
        {
            return Err(unsupported_modified(
                "P-27.6.3 second spiro component is not a saturated carbon monocycle",
            ));
        }
    }
    let added_edges = graph
        .bonds
        .iter()
        .filter(|bond| {
            added.contains(&indices[bond.atoms[0].as_str()])
                && added.contains(&indices[bond.atoms[1].as_str()])
        })
        .collect::<Vec<_>>();
    if added_edges.len() != ring_size
        || added_edges.iter().any(|bond| bond.kind != BondKind::Single)
    {
        return Err(unsupported_modified(
            "P-27.6.3 second spiro component is not one saturated ring",
        ));
    }

    let endpoints = core_neighbors(apex);
    let mut recovered = graph.clone();
    let removed = added
        .iter()
        .map(|index| graph.atoms[*index].id.as_str())
        .collect::<Vec<_>>();
    remove_atoms(&mut recovered, &removed)?;
    let base = fullerene_graph(parent_atoms, parent_bonds, false)?;
    let recovered_indices = recovered
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let actual_endpoints = endpoints
        .iter()
        .map(|index| recovered_indices[graph.atoms[*index].id.as_str()])
        .collect::<Vec<_>>();
    let mut candidates = Vec::new();
    for mapping in fullerene_parent_assignments(parent_atoms, &base, &recovered)? {
        let mut pair = actual_endpoints
            .iter()
            .map(|endpoint| {
                mapping
                    .iter()
                    .position(|actual| actual == endpoint)
                    .expect("fullerene assignment contains fused-spiro endpoint")
                    + 1
            })
            .collect::<Vec<_>>();
        pair.sort_unstable();
        let candidate = p276_fused_cyclopropa_spiro_graph(
            parent_atoms,
            parent_bonds,
            [pair[0], pair[1]],
            ring_size,
        )?;
        if fullerene_graphs_exact_match(&candidate, graph)? {
            candidates.push([pair[0], pair[1]]);
        }
    }
    candidates.sort();
    candidates.dedup();
    let pair = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified("P-27.6.3 fused-ring spiro parent numbering was not recoverable")
    })?;
    let ring_name = simple_cycloalkane_name(ring_size)?;
    if ring_size == 3 {
        Ok(format!(
            "spiro[cyclopropa[{},{}]{parent_suffix}-3′,1″-cyclopropane]",
            pair[0], pair[1]
        ))
    } else {
        Ok(format!(
            "spiro[{ring_name}-1,3″-cyclopropa[{},{}]{parent_suffix}]",
            pair[0], pair[1]
        ))
    }
}

fn parse_generic_p276_homo_spiro(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.6.3/P-24.5, PDF pp. 287-288: a pristine fullerene cannot itself
    // supply a spiro atom. Here the shared atom is created by a homo
    // insertion and the saturated monocycle is the other spiro component.
    let body = name
        .strip_prefix("spiro[")
        .and_then(|body| body.strip_suffix(']'))
        .ok_or_else(|| unsupported_modified(name))?;
    let (component_locants, homo) = body
        .split_once("-[")
        .ok_or_else(|| unsupported_modified(name))?;
    let (compound, parent) = homo
        .split_once("]homo")
        .ok_or_else(|| unsupported_modified(name))?;
    let (parent_atoms, parent_bonds, parent_label) = match parent {
        "(C60-Ih)[5,6]fullerene" => (60, C60_BONDS, "C60"),
        "(C70-D5h(6))[5,6]fullerene" => (70, C70_BONDS, "C70"),
        _ => return Err(unsupported_modified(name)),
    };
    let (left, right, letter) =
        parse_homo_compound_locant_for(compound, parent_bonds, parent_label)?;
    let spiro_suffix = format!(",{left}′{letter}");
    let component = component_locants
        .strip_suffix(&spiro_suffix)
        .ok_or_else(|| {
            invalid("P-27.6.3 spiro locant does not match the homo inserted atom".into())
        })?;
    let (ring_name, ring_locant) = component
        .rsplit_once('-')
        .ok_or_else(|| unsupported_modified(name))?;
    let ring_locant = ring_locant
        .parse::<usize>()
        .map_err(|error| invalid(error.to_string()))?;
    let ring_graph = if let Some(ring_size) = simple_cycloalkane_size(ring_name) {
        if ring_locant != 1 {
            return Err(invalid(
                "P-24.5 saturated cycloalkane spiro component uses locant 1".into(),
            ));
        }
        let mut ring = ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            atoms: Vec::new(),
            bonds: Vec::new(),
            stereo: Vec::new(),
            components: vec![ComponentV1 {
                id: "p276-spiro-component".into(),
                atoms: Vec::new(),
                count: 1,
            }],
            assumptions: Vec::new(),
        };
        for locant in 1..=ring_size {
            push_atom(&mut ring, &format!("a{locant}"), 6, 2);
        }
        let ids = (1..=ring_size)
            .map(|locant| format!("a{locant}"))
            .collect::<Vec<_>>();
        let mut closed = ids.iter().map(String::as_str).collect::<Vec<_>>();
        closed.push(&ids[0]);
        add_path(&mut ring, &closed)?;
        ring.components[0].atoms = ids;
        ring
    } else {
        let parsed_ring = parse_hantzsch_widman_name(ring_name).map_err(invalid)?;
        if parsed_ring.saturation != HwSaturation::Saturated {
            return Err(unsupported_modified(
                "P-27.6.3 heteromonocycle route currently requires a saturated Hantzsch-Widman component",
            ));
        }
        parsed_ring.graph
    };
    if ring_locant == 0 || ring_locant > ring_graph.atoms.len() {
        return Err(invalid(
            "P-27.6.3 component spiro locant is outside its ring".into(),
        ));
    }
    let ring_shared = &ring_graph.atoms[ring_locant - 1];
    if ring_shared.atomic_number != 6
        || ring_shared.implicit_hydrogens != 2
        || graph_neighbors(&ring_graph, &ring_shared.id).len() != 2
    {
        return Err(invalid(
            "P-27.6.3 homo carbon can replace only a saturated divalent ring carbon spiro site"
                .into(),
        ));
    }
    let base_name = format!("{compound}H-{compound}-homo{parent}");
    let mut parsed =
        parse_generic_homo_parent(&base_name, parent, parent_atoms, parent_bonds, parent_label)?;
    let spiro_id = format!("homo{left}_{right}_{letter}");
    parsed
        .graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == spiro_id)
        .expect("parsed homo graph contains its spiro atom")
        .implicit_hydrogens = 0;
    let shared_component_id = ring_shared.id.clone();
    let ring_ids = ring_graph
        .atoms
        .iter()
        .map(|atom| {
            (
                atom.id.clone(),
                if atom.id == shared_component_id {
                    spiro_id.clone()
                } else {
                    format!("spiro_{}", atom.id)
                },
            )
        })
        .collect::<HashMap<_, _>>();
    for atom in &ring_graph.atoms {
        if atom.id == shared_component_id {
            continue;
        }
        let mut inserted = atom.clone();
        inserted.id = ring_ids[&atom.id].clone();
        parsed.graph.atoms.push(inserted);
    }
    for bond in &ring_graph.bonds {
        let left = &ring_ids[&bond.atoms[0]];
        let right = &ring_ids[&bond.atoms[1]];
        add_single_bond(&mut parsed.graph, left, right)?;
        if bond.kind != BondKind::Single {
            set_bond_kind(&mut parsed.graph, left, right, bond.kind)?;
        }
    }
    parsed.graph.components[0].atoms = parsed
        .graph
        .atoms
        .iter()
        .map(|atom| atom.id.clone())
        .collect();
    parsed.graph.validate().map_err(invalid)?;
    let canonical_name = name_generic_p276_homo_spiro(&parsed.graph)?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.6.3 homo spiro name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph: parsed.graph,
        canonical_name,
        decisions: modified_decisions(name),
    })
}

fn name_generic_p276_homo_spiro(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-27.6.3/P-24.5: remove the saturated monocycle except for its shared
    // atom, restore that atom as a homo methylene, and recover both component
    // locants from the resulting canonical homofullerene.
    let shared_candidates = graph
        .atoms
        .iter()
        .filter(|atom| {
            atom.atomic_number == 6
                && atom.formal_charge == 0
                && atom.radical == RadicalState::None
                && atom.implicit_hydrogens == 0
                && graph_neighbors(graph, &atom.id).len() == 4
                && graph_neighbors(graph, &atom.id)
                    .iter()
                    .filter(|neighbor| graph_neighbors(graph, neighbor).len() == 2)
                    .count()
                    == 2
        })
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    if shared_candidates.len() != 1 {
        return Err(unsupported_modified(
            "P-27.6.3 graph must expose one tetracoordinate homo carbon with two ring neighbors",
        ));
    }
    let shared_id = &shared_candidates[0];
    let first_external = graph_neighbors(graph, shared_id)
        .into_iter()
        .find(|neighbor| graph_neighbors(graph, neighbor).len() == 2)
        .expect("shared candidate has two degree-two ring neighbors");
    let mut external = HashSet::from([first_external]);
    let mut queue = std::collections::VecDeque::from(external.iter().cloned().collect::<Vec<_>>());
    while let Some(atom) = queue.pop_front() {
        for neighbor in graph_neighbors(graph, &atom) {
            if neighbor != *shared_id
                && graph_neighbors(graph, &neighbor).len() == 2
                && external.insert(neighbor.clone())
            {
                queue.push_back(neighbor);
            }
        }
    }
    let ring_atoms = external.len() + 1;
    if ring_atoms < 3 {
        return Err(unsupported_modified(
            "P-27.6.3 nonshared component atoms do not form a saturated monocycle",
        ));
    }
    // The original size ranges inferred C60 versus C70 from a C3-C10
    // terminal ring and became ambiguous as soon as the ordinary P-24
    // monocycle domain was restored. Removing the nonshared ring path leaves
    // exactly the cage plus its one homo insertion, so the parent size is
    // determined structurally for every ring size.
    let parent_atoms = graph
        .atoms
        .len()
        .checked_sub(external.len() + 1)
        .ok_or_else(|| unsupported_modified("P-27.6.3 invalid spiro component size"))?;
    let (parent_bonds, parent_suffix, parent_label) = match parent_atoms {
        60 => (C60_BONDS, "(C60-Ih)[5,6]fullerene", "C60"),
        70 => (C70_BONDS, "(C70-D5h(6))[5,6]fullerene", "C70"),
        _ => {
            return Err(unsupported_modified(
                "P-27.6.3 generic route does not reduce to a C60 or C70 homofullerene",
            ));
        }
    };
    let boundary = external
        .iter()
        .flat_map(|id| {
            graph_neighbors(graph, id)
                .into_iter()
                .filter(|neighbor| !external.contains(neighbor))
        })
        .collect::<Vec<_>>();
    if boundary.len() != 2 || boundary.iter().any(|id| id != shared_id) {
        return Err(unsupported_modified(
            "P-27.6.3 monocycle must share only the homo carbon",
        ));
    }
    let internal_edges = graph
        .bonds
        .iter()
        .filter(|bond| external.contains(&bond.atoms[0]) && external.contains(&bond.atoms[1]))
        .count();
    if internal_edges + 1 != external.len() {
        return Err(unsupported_modified(
            "P-27.6.3 nonshared monocycle atoms must form one path",
        ));
    }
    let mut component = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: graph
            .atoms
            .iter()
            .filter(|atom| external.contains(&atom.id) || atom.id == *shared_id)
            .cloned()
            .collect(),
        bonds: graph
            .bonds
            .iter()
            .filter(|bond| {
                (external.contains(&bond.atoms[0]) || bond.atoms[0] == *shared_id)
                    && (external.contains(&bond.atoms[1]) || bond.atoms[1] == *shared_id)
            })
            .cloned()
            .collect(),
        stereo: Vec::new(),
        components: Vec::new(),
        assumptions: Vec::new(),
    };
    component
        .atoms
        .iter_mut()
        .find(|atom| atom.id == *shared_id)
        .expect("component retains shared atom")
        .implicit_hydrogens = 2;
    component.components.push(ComponentV1 {
        id: "p276-spiro-component".into(),
        atoms: component.atoms.iter().map(|atom| atom.id.clone()).collect(),
        count: 1,
    });
    component.validate().map_err(invalid)?;
    let (ring_name, ring_locant) = if component.atoms.iter().all(|atom| atom.atomic_number == 6)
        && component
            .bonds
            .iter()
            .all(|bond| bond.kind == BondKind::Single)
    {
        (simple_cycloalkane_name(ring_atoms)?, 1)
    } else {
        let named = name_hantzsch_widman_graph(&component).map_err(invalid)?;
        if named.saturation != HwSaturation::Saturated {
            return Err(unsupported_modified(
                "P-27.6.3 generic heteromonocycle spiro route requires a saturated component",
            ));
        }
        let canonical = parse_hantzsch_widman_name(&named.name).map_err(invalid)?;
        let actual_shared = component
            .atoms
            .iter()
            .position(|atom| atom.id == *shared_id)
            .expect("component retains shared atom");
        let ring_locant = isomorphism_assignments(&canonical.graph, &component)
            .map_err(invalid)?
            .into_iter()
            .filter_map(|mapping| {
                mapping
                    .iter()
                    .position(|actual| *actual == actual_shared)
                    .map(|locant| locant + 1)
            })
            .min()
            .ok_or_else(|| {
                unsupported_modified(
                    "P-27.6.3 could not map the shared carbon into the canonical heteromonocycle",
                )
            })?;
        (named.name, ring_locant)
    };
    let mut restored = graph.clone();
    let refs = external.iter().map(String::as_str).collect::<Vec<_>>();
    remove_atoms(&mut restored, &refs)?;
    restored
        .atoms
        .iter_mut()
        .find(|atom| atom.id == *shared_id)
        .expect("restored graph retains the shared atom")
        .implicit_hydrogens = 2;
    let homo_name = name_generic_homo_parent(
        &restored,
        parent_atoms,
        parent_bonds,
        parent_suffix,
        parent_label,
    )?;
    let canonical = parse_generic_homo_parent(
        &homo_name,
        parent_suffix,
        parent_atoms,
        parent_bonds,
        parent_label,
    )?;
    let compound = homo_name
        .strip_suffix(parent_suffix)
        .and_then(|stem| stem.rsplit_once('-').map(|(prefix, _)| prefix))
        .and_then(|prefix| prefix.rsplit_once('-').map(|(_, operation)| operation))
        .ok_or_else(|| invalid("P-27.6.3 failed to recover homo locant".into()))?;
    let (left, right, letter) =
        parse_homo_compound_locant_for(compound, parent_bonds, parent_label)?;
    let canonical_spiro = canonical
        .graph
        .atoms
        .iter()
        .position(|atom| atom.id == format!("homo{left}_{right}_{letter}"))
        .expect("canonical homo graph contains inserted atom");
    let actual_shared = restored
        .atoms
        .iter()
        .position(|atom| atom.id == *shared_id)
        .expect("restored graph retains shared atom");
    let mappings = isomorphism_assignments(&canonical.graph, &restored).map_err(invalid)?;
    if !mappings
        .iter()
        .any(|mapping| mapping[canonical_spiro] == actual_shared)
    {
        return Err(unsupported_modified(
            "P-27.6.3 shared atom is not the canonical homo insertion",
        ));
    }
    Ok(format!(
        "spiro[{ring_name}-{ring_locant},{left}′{letter}-[{compound}]homo{parent_suffix}]"
    ))
}

fn parse_generic_p276_benzeno_bridge(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.6.2, PDF pp. 286-287, delegates ring bridges to P-25.4.  The
    // printed `[1,2]benzeno` bridge is therefore parsed as an actual
    // 1,2-phenylene graph attached to two nonadjacent fullerene atoms, not as
    // a memorized C70 name.
    let (body, atom_count, parent_bonds, parent_suffix) =
        if let Some(body) = name.strip_suffix("(C60-Ih)[5,6]fullerene") {
            (body, 60, C60_BONDS, "(C60-Ih)[5,6]fullerene")
        } else if let Some(body) = name.strip_suffix("(C70-D5h(6))[5,6]fullerene") {
            (body, 70, C70_BONDS, "(C70-D5h(6))[5,6]fullerene")
        } else {
            return Err(unsupported_modified(name));
        };
    let locants = body
        .strip_suffix("-[1,2]benzeno")
        .ok_or_else(|| unsupported_modified(name))?;
    let pair = parse_fullerene_pair(locants)?;
    let graph = p276_benzeno_bridge_graph(atom_count, parent_bonds, pair)?;
    let canonical_name = name_generic_p276_benzeno_bridge(&graph)?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.6.2 [1,2]benzeno bridge; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name: format!("{},{}-[1,2]benzeno{parent_suffix}", pair.0, pair.1),
        decisions: modified_decisions(name),
    })
}

fn p276_benzeno_bridge_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    pair: (usize, usize),
) -> Result<ChemicalGraphV1, NamingFailure> {
    if pair.0 == 0 || pair.1 > atom_count {
        return Err(invalid(
            "P-27.6.2 benzeno bridge locant is outside its fullerene parent".into(),
        ));
    }
    if parent_bonds.iter().any(|(left, right, _)| {
        (*left == pair.0 && *right == pair.1) || (*left == pair.1 && *right == pair.0)
    }) {
        return Err(invalid(
            "P-27.6.2 benzeno bridge endpoints must be nonadjacent fullerene atoms".into(),
        ));
    }
    let mut graph = fullerene_graph(atom_count, parent_bonds, false)?;
    let ring = (1..=6)
        .map(|offset| format!("a{}", atom_count + offset))
        .collect::<Vec<_>>();
    for (offset, id) in ring.iter().enumerate() {
        // P-25.4.2.2/P-27.6.2: the cited 1,2-phenylene bridge loses H at
        // its two attachment atoms and retains one H on the other four.
        push_atom(&mut graph, id, 6, u8::from(offset >= 2));
    }
    add_single_bond(&mut graph, &format!("a{}", pair.0), &ring[0])?;
    add_single_bond(&mut graph, &format!("a{}", pair.1), &ring[1])?;
    let ring_refs = ring.iter().map(String::as_str).collect::<Vec<_>>();
    let mut closed = ring_refs.clone();
    closed.push(ring_refs[0]);
    add_path(&mut graph, &closed)?;
    let mut excluded = vec![format!("a{}", pair.0), format!("a{}", pair.1)];
    excluded.extend(ring.iter().cloned());
    assign_kekule_matching(&mut graph, &excluded)?;
    for (left, right) in [(0, 1), (2, 3), (4, 5)] {
        set_bond_kind(&mut graph, &ring[left], &ring[right], BondKind::Double)?;
    }
    for (offset, id) in ring.iter().enumerate() {
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *id)
            .expect("P-27.6.2 benzeno atom was inserted")
            .implicit_hydrogens = u8::from(offset >= 2);
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn name_generic_p276_benzeno_bridge(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-27.6.2, PDF p. 287: the four hydrogen-bearing degree-two carbons
    // uniquely expose the 1,2-phenylene path. Recover its two adjacent
    // substituted ring atoms, remove the complete ring, and compare all
    // symmetry-equivalent fullerene attachment pairs before rendering.
    for (parent_atoms, parent_bonds, parent_suffix) in [
        (60, C60_BONDS, "(C60-Ih)[5,6]fullerene"),
        (70, C70_BONDS, "(C70-D5h(6))[5,6]fullerene"),
    ] {
        if graph.atoms.len() != parent_atoms + 6 {
            continue;
        }
        let degree_two = graph
            .atoms
            .iter()
            .filter(|atom| {
                atom.atomic_number == 6
                    && atom.formal_charge == 0
                    && atom.radical == RadicalState::None
                    && atom.implicit_hydrogens == 1
                    && graph_neighbors(graph, &atom.id).len() == 2
            })
            .map(|atom| atom.id.clone())
            .collect::<HashSet<_>>();
        if degree_two.len() != 4 {
            continue;
        }
        let internal_degree = |id: &str| {
            graph_neighbors(graph, id)
                .iter()
                .filter(|neighbor| degree_two.contains(*neighbor))
                .count()
        };
        if degree_two
            .iter()
            .filter(|id| internal_degree(id) == 1)
            .count()
            != 2
            || degree_two
                .iter()
                .filter(|id| internal_degree(id) == 2)
                .count()
                != 2
        {
            continue;
        }
        let terminals = degree_two
            .iter()
            .filter(|id| internal_degree(id) == 1)
            .collect::<Vec<_>>();
        let substituted = terminals
            .iter()
            .map(|terminal| {
                graph_neighbors(graph, terminal)
                    .into_iter()
                    .find(|neighbor| !degree_two.contains(neighbor))
                    .ok_or_else(|| unsupported_modified("P-27.6.2 broken benzeno bridge path"))
            })
            .collect::<Result<Vec<_>, _>>()?;
        if substituted.len() != 2
            || substituted[0] == substituted[1]
            || substituted.iter().any(|id| {
                graph
                    .atoms
                    .iter()
                    .find(|atom| atom.id == *id)
                    .is_none_or(|atom| {
                        atom.atomic_number != 6
                            || atom.implicit_hydrogens != 0
                            || graph_neighbors(graph, id).len() != 3
                    })
            })
        {
            continue;
        }
        let ring = degree_two
            .iter()
            .cloned()
            .chain(substituted.iter().cloned())
            .collect::<HashSet<_>>();
        let ring_bonds = graph
            .bonds
            .iter()
            .filter(|bond| ring.contains(&bond.atoms[0]) && ring.contains(&bond.atoms[1]))
            .collect::<Vec<_>>();
        if ring_bonds.len() != 6
            || ring_bonds
                .iter()
                .filter(|bond| bond.kind == BondKind::Double)
                .count()
                != 3
            || ring_bonds
                .iter()
                .filter(|bond| bond.kind == BondKind::Single)
                .count()
                != 3
            || !graph.bonds.iter().any(|bond| {
                bond.kind == BondKind::Double
                    && bond.atoms.contains(&substituted[0])
                    && bond.atoms.contains(&substituted[1])
            })
        {
            continue;
        }
        let endpoints = substituted
            .iter()
            .map(|ring_atom| {
                graph_neighbors(graph, ring_atom)
                    .into_iter()
                    .filter(|neighbor| !ring.contains(neighbor))
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        if endpoints.iter().any(|values| values.len() != 1) || endpoints[0][0] == endpoints[1][0] {
            continue;
        }
        let mut recovered = graph.clone();
        let removed = ring.iter().map(String::as_str).collect::<Vec<_>>();
        remove_atoms(&mut recovered, &removed)?;
        if recovered.atoms.len() != parent_atoms {
            continue;
        }
        let base = fullerene_graph(parent_atoms, parent_bonds, false)?;
        let recovered_indices = recovered
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (atom.id.as_str(), index))
            .collect::<HashMap<_, _>>();
        let actual_endpoints = endpoints
            .iter()
            .map(|values| recovered_indices[values[0].as_str()])
            .collect::<Vec<_>>();
        let mut candidates = Vec::new();
        for mapping in fullerene_parent_assignments(parent_atoms, &base, &recovered)? {
            let mut pair = [
                mapping
                    .iter()
                    .position(|actual| *actual == actual_endpoints[0])
                    .expect("fullerene assignment contains first benzeno endpoint")
                    + 1,
                mapping
                    .iter()
                    .position(|actual| *actual == actual_endpoints[1])
                    .expect("fullerene assignment contains second benzeno endpoint")
                    + 1,
            ];
            pair.sort_unstable();
            let rebuilt =
                p276_benzeno_bridge_graph(parent_atoms, parent_bonds, (pair[0], pair[1]))?;
            if fullerene_graphs_exact_match(&rebuilt, graph)? {
                candidates.push(pair);
            }
        }
        candidates.sort_unstable();
        candidates.dedup();
        if let Some(pair) = candidates.first() {
            return Ok(format!(
                "{},{}-[1,2]benzeno{parent_suffix}",
                pair[0], pair[1]
            ));
        }
    }
    Err(unsupported_modified(
        "P-27.6.2 graph is not a simple [1,2]benzeno fullerene bridge",
    ))
}

fn parse_generic_p276_cyclopenta_nor(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.6.1, PDF pp. 285-286: the cyclopenta component retains its
    // maximally noncumulative diene pattern while the fullerene remains the
    // parent after the independently cited nor deletion.
    let (body, atom_count, parent_bonds, parent_suffix, parent_label) =
        if let Some(body) = name.strip_suffix("(C60-Ih)[5,6]fullerene") {
            (body, 60, C60_BONDS, "(C60-Ih)[5,6]fullerene", "C60")
        } else if let Some(body) = name.strip_suffix("(C70-D5h(6))[5,6]fullerene") {
            (body, 70, C70_BONDS, "(C70-D5h(6))[5,6]fullerene", "C70")
        } else {
            return Err(unsupported_modified(name));
        };
    let fusion = body
        .strip_prefix("3′H-cyclopenta[")
        .ok_or_else(|| unsupported_modified(name))?;
    let (pair, nor_operation) = fusion
        .split_once("]-")
        .ok_or_else(|| unsupported_modified(name))?;
    let pair = parse_fullerene_pair(pair)?;
    let nor = parse_nor_operation_for(nor_operation, atom_count, parent_label)?;
    let graph = p276_cyclopenta_nor_graph(atom_count, parent_bonds, [pair.0, pair.1], &nor)?;
    let canonical_name = name_generic_p276_cyclopenta_nor(&graph)?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.6.1 cyclopenta/nor name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name: format!(
            "3′H-cyclopenta[{},{}]-{}{parent_suffix}",
            pair.0,
            pair.1,
            render_c60_nor_operation(&nor)?
        ),
        decisions: modified_decisions(name),
    })
}

fn p276_cyclopenta_nor_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    pair: [usize; 2],
    nor: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    if pair[0] == 0
        || pair[0] >= pair[1]
        || pair[1] > atom_count
        || nor.contains(&pair[0])
        || nor.contains(&pair[1])
        || !parent_bonds.iter().any(|(left, right, _)| {
            (*left == pair[0] && *right == pair[1]) || (*left == pair[1] && *right == pair[0])
        })
    {
        return Err(invalid(
            "P-27.6.1 cyclopenta fusion requires one surviving fullerene bond".into(),
        ));
    }
    let mut graph = fullerene_graph(atom_count, parent_bonds, false)?;
    let deleted = nor
        .iter()
        .map(|locant| format!("a{locant}"))
        .collect::<Vec<_>>();
    remove_atoms(
        &mut graph,
        &deleted.iter().map(String::as_str).collect::<Vec<_>>(),
    )?;
    for (id, hydrogens) in [("fusion1", 1), ("fusion2", 2), ("fusion3", 1)] {
        push_atom(&mut graph, id, 6, hydrogens);
    }
    add_path(
        &mut graph,
        &[
            &format!("a{}", pair[0]),
            "fusion1",
            "fusion2",
            "fusion3",
            &format!("a{}", pair[1]),
        ],
    )?;
    let excluded = vec![
        format!("a{}", pair[0]),
        format!("a{}", pair[1]),
        "fusion1".into(),
        "fusion2".into(),
        "fusion3".into(),
    ];
    let forbidden = vec![[format!("a{}", pair[0]), format!("a{}", pair[1])]];
    assign_kekule_matching_avoiding(&mut graph, &excluded, &forbidden)?;
    for (left, right) in [
        (format!("a{}", pair[0]), "fusion1".to_owned()),
        ("fusion3".to_owned(), format!("a{}", pair[1])),
    ] {
        set_bond_kind(&mut graph, &left, &right, BondKind::Double)?;
    }
    for (id, hydrogens) in [("fusion1", 1), ("fusion2", 2), ("fusion3", 1)] {
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == id)
            .expect("P-27.6.1 cyclopenta atom remains in graph")
            .implicit_hydrogens = hydrogens;
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn name_generic_p276_cyclopenta_nor(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    for (atom_count, parent_bonds, parent_suffix, pin_base) in [
        (
            60,
            C60_BONDS,
            "(C60-Ih)[5,6]fullerene",
            FullerenePinBase::C60,
        ),
        (
            70,
            C70_BONDS,
            "(C70-D5h(6))[5,6]fullerene",
            FullerenePinBase::C70,
        ),
    ] {
        if graph.atoms.len() < 4 || graph.atoms.len() >= atom_count + 3 {
            continue;
        }
        let centers = graph
            .atoms
            .iter()
            .filter(|atom| {
                atom.atomic_number == 6
                    && atom.implicit_hydrogens == 2
                    && graph_neighbors(graph, &atom.id).len() == 2
                    && graph
                        .bonds
                        .iter()
                        .filter(|bond| bond.atoms.contains(&atom.id))
                        .all(|bond| bond.kind == BondKind::Single)
            })
            .map(|atom| atom.id.clone())
            .collect::<Vec<_>>();
        let base = fullerene_graph(atom_count, parent_bonds, false)?;
        let mut candidates = Vec::<(Vec<usize>, [usize; 2])>::new();
        for center in centers {
            let sides = graph_neighbors(graph, &center);
            if sides.len() != 2
                || sides.iter().any(|id| {
                    graph
                        .atoms
                        .iter()
                        .find(|atom| atom.id == *id)
                        .is_none_or(|atom| {
                            atom.atomic_number != 6
                                || atom.implicit_hydrogens != 1
                                || graph_neighbors(graph, id).len() != 2
                        })
                })
            {
                continue;
            }
            let endpoints = sides
                .iter()
                .map(|side| {
                    graph_neighbors(graph, side)
                        .into_iter()
                        .find(|neighbor| neighbor != &center)
                })
                .collect::<Option<Vec<_>>>();
            let Some(endpoints) = endpoints else {
                continue;
            };
            if endpoints[0] == endpoints[1]
                || sides.iter().zip(&endpoints).any(|(side, endpoint)| {
                    graph
                        .bonds
                        .iter()
                        .find(|bond| bond.atoms.contains(side) && bond.atoms.contains(endpoint))
                        .is_none_or(|bond| bond.kind != BondKind::Double)
                })
            {
                continue;
            }
            let added = [sides[0].clone(), center.clone(), sides[1].clone()];
            let mut recovered = graph.clone();
            remove_atoms(
                &mut recovered,
                &added.iter().map(String::as_str).collect::<Vec<_>>(),
            )?;
            if recovered.atoms.is_empty() || recovered.atoms.len() >= atom_count {
                continue;
            }
            let recovered_index = recovered
                .atoms
                .iter()
                .enumerate()
                .map(|(index, atom)| (atom.id.as_str(), index))
                .collect::<HashMap<_, _>>();
            let recovered_adjacency = graph_adjacency(&recovered);
            let parent_rings = fullerene_five_six_membered_rings(pin_base);
            for mapping in induced_c60_assignments(&recovered, &base)? {
                if !mapping_meets_fullerene_pin_threshold(
                    &recovered,
                    &mapping,
                    &recovered_adjacency,
                    &parent_rings,
                    pin_base,
                ) {
                    continue;
                }
                let retained = mapping.iter().copied().collect::<HashSet<_>>();
                let nor = (0..atom_count)
                    .filter(|parent| !retained.contains(parent))
                    .map(|parent| parent + 1)
                    .collect::<Vec<_>>();
                let mut pair = [
                    mapping[recovered_index[endpoints[0].as_str()]] + 1,
                    mapping[recovered_index[endpoints[1].as_str()]] + 1,
                ];
                pair.sort_unstable();
                if !parent_bonds.iter().any(|(left, right, _)| {
                    (*left == pair[0] && *right == pair[1])
                        || (*left == pair[1] && *right == pair[0])
                }) {
                    continue;
                }
                let candidate = p276_cyclopenta_nor_graph(atom_count, parent_bonds, pair, &nor)?;
                let mut ids = recovered
                    .atoms
                    .iter()
                    .enumerate()
                    .map(|(actual, atom)| (format!("a{}", mapping[actual] + 1), atom.id.clone()))
                    .collect::<HashMap<_, _>>();
                let first_is_low = mapping[recovered_index[endpoints[0].as_str()]] + 1 == pair[0];
                let oriented = if first_is_low {
                    [sides[0].clone(), center.clone(), sides[1].clone()]
                } else {
                    [sides[1].clone(), center.clone(), sides[0].clone()]
                };
                for (id, actual) in ["fusion1", "fusion2", "fusion3"].into_iter().zip(oriented) {
                    ids.insert(id.into(), actual);
                }
                if p276_exact_match_under_ids(&candidate, graph, &ids) {
                    candidates.push((nor, pair));
                }
            }
        }
        candidates.sort();
        candidates.dedup();
        if let Some((nor, pair)) = candidates.into_iter().next() {
            return Ok(format!(
                "3′H-cyclopenta[{},{}]-{}{parent_suffix}",
                pair[0],
                pair[1],
                render_c60_nor_operation(&nor)?
            ));
        }
    }
    Err(unsupported_modified(
        "P-27.6.1 graph is not a cyclopenta-fused norfullerene",
    ))
}

fn parse_generic_p276_repeated_etheno_nor(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.6.2, PDF p. 287: the printed pentaetheno/decanor parent combines
    // repeated, independently numbered two-carbon bridges with a preceding
    // cage deletion. The bridge locants are cited before the nor operation.
    let (body, atom_count, parent_bonds, parent_label) =
        if let Some(body) = name.strip_suffix("(C60-Ih)[5,6]fullerene") {
            (body, 60, C60_BONDS, "C60")
        } else if let Some(body) = name.strip_suffix("(C70-D5h(6))[5,6]fullerene") {
            (body, 70, C70_BONDS, "C70")
        } else {
            return Err(unsupported_modified(name));
        };
    let (prefix_and_nor_locants, nor_term) = body
        .rsplit_once('-')
        .ok_or_else(|| unsupported_modified(name))?;
    let (bridge_part, nor_locants) = prefix_and_nor_locants
        .rsplit_once('-')
        .ok_or_else(|| unsupported_modified(name))?;
    let (bridge_locants, bridge_term) = bridge_part
        .rsplit_once('-')
        .ok_or_else(|| unsupported_modified(name))?;
    let bridge_count = parse_basic_numerical_term(
        bridge_term
            .strip_suffix("etheno")
            .ok_or_else(|| unsupported_modified(name))?,
    )
    .map_err(invalid)?;
    if bridge_count < 2 {
        return Err(invalid(
            "P-27.6.2 repeated etheno route requires a multiplicative prefix".into(),
        ));
    }
    let bridge_pairs = bridge_locants
        .split(':')
        .map(parse_fullerene_pair)
        .map(|pair| pair.map(|(left, right)| [left, right]))
        .collect::<Result<Vec<_>, _>>()?;
    if bridge_pairs.len() != bridge_count {
        return Err(invalid(
            "P-27.6.2 etheno multiplier does not match its attachment pairs".into(),
        ));
    }
    let nor = parse_nor_operation_for(
        &format!("{nor_locants}-{nor_term}"),
        atom_count,
        parent_label,
    )?;
    let graph = p276_repeated_etheno_nor_graph(atom_count, parent_bonds, &bridge_pairs, &nor)?;
    let canonical_name = name_generic_p276_repeated_etheno_nor(&graph)?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.6.2 repeated etheno/nor name; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions(name),
    })
}

fn p276_repeated_etheno_nor_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    bridges: &[[usize; 2]],
    nor: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    if bridges.len() < 2 || nor.is_empty() {
        return Err(invalid(
            "P-27.6.2 repeated bridge/nor composition requires both operations".into(),
        ));
    }
    let mut graph = fullerene_graph(atom_count, parent_bonds, false)?;
    let deleted = nor
        .iter()
        .map(|locant| format!("a{locant}"))
        .collect::<Vec<_>>();
    remove_atoms(
        &mut graph,
        &deleted.iter().map(String::as_str).collect::<Vec<_>>(),
    )?;
    let mut excluded = Vec::new();
    let mut double_bonds = Vec::new();
    for (index, [left, right]) in bridges.iter().copied().enumerate() {
        if left == 0
            || right > atom_count
            || left >= right
            || nor.contains(&left)
            || nor.contains(&right)
        {
            return Err(invalid(
                "P-27.6.2 bridge endpoints must be distinct surviving fullerene locants".into(),
            ));
        }
        let first = format!("bridge{}_1", index + 1);
        let second = format!("bridge{}_2", index + 1);
        push_atom(&mut graph, &first, 6, 1);
        push_atom(&mut graph, &second, 6, 1);
        add_path(
            &mut graph,
            &[
                &format!("a{right}"),
                first.as_str(),
                second.as_str(),
                &format!("a{left}"),
            ],
        )?;
        excluded.extend([
            format!("a{left}"),
            format!("a{right}"),
            first.clone(),
            second.clone(),
        ]);
        double_bonds.push([first, second]);
    }
    assign_kekule_matching(&mut graph, &excluded)?;
    for [left, right] in double_bonds {
        set_bond_kind(&mut graph, &left, &right, BondKind::Double)?;
        for id in [left, right] {
            graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == id)
                .expect("P-27.6.2 inserted etheno atom remains in graph")
                .implicit_hydrogens = 1;
        }
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn p276_exact_match_under_ids(
    canonical: &ChemicalGraphV1,
    actual: &ChemicalGraphV1,
    ids: &HashMap<String, String>,
) -> bool {
    if canonical.atoms.len() != actual.atoms.len()
        || canonical.bonds.len() != actual.bonds.len()
        || ids.len() != canonical.atoms.len()
    {
        return false;
    }
    for atom in &canonical.atoms {
        let Some(actual_id) = ids.get(&atom.id) else {
            return false;
        };
        let Some(other) = actual
            .atoms
            .iter()
            .find(|candidate| candidate.id == *actual_id)
        else {
            return false;
        };
        if atom.atomic_number != other.atomic_number
            || atom.isotope != other.isotope
            || atom.formal_charge != other.formal_charge
            || atom.radical != other.radical
            || atom.implicit_hydrogens != other.implicit_hydrogens
        {
            return false;
        }
    }
    canonical.bonds.iter().all(|bond| {
        let Some(left) = ids.get(&bond.atoms[0]) else {
            return false;
        };
        let Some(right) = ids.get(&bond.atoms[1]) else {
            return false;
        };
        actual.bonds.iter().any(|other| {
            ((other.atoms[0] == *left && other.atoms[1] == *right)
                || (other.atoms[0] == *right && other.atoms[1] == *left))
                && other.kind == bond.kind
                && other.dative_direction == bond.dative_direction
        })
    })
}

fn name_generic_p276_repeated_etheno_nor(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-27.4.5/P-27.6.2 join: enumerate possible ethene bridge pairs,
    // recover the induced numbered cage fragment, compare nor locants before
    // bridge attachment pairs, and accept only exact reconstruction.
    for (atom_count, parent_bonds, parent_suffix, parent_label, pin_base) in [
        (
            60,
            C60_BONDS,
            "(C60-Ih)[5,6]fullerene",
            "C60",
            FullerenePinBase::C60,
        ),
        (
            70,
            C70_BONDS,
            "(C70-D5h(6))[5,6]fullerene",
            "C70",
            FullerenePinBase::C70,
        ),
    ] {
        // Two etheno bridges add four atoms and nor must remove at least
        // one. Reject unrelated larger P-27.6 graphs before subset search.
        if graph.atoms.len() > atom_count + 3 {
            continue;
        }
        let possible_pairs = graph
            .bonds
            .iter()
            .filter_map(|bond| {
                if bond.kind != BondKind::Double {
                    return None;
                }
                let atoms = bond
                    .atoms
                    .iter()
                    .map(|id| graph.atoms.iter().find(|atom| atom.id == *id))
                    .collect::<Option<Vec<_>>>()?;
                (atoms.iter().all(|atom| {
                    atom.atomic_number == 6
                        && atom.formal_charge == 0
                        && atom.radical == RadicalState::None
                        && atom.implicit_hydrogens == 1
                        && graph_neighbors(graph, &atom.id).len() == 2
                }))
                .then(|| bond.atoms.clone())
            })
            .collect::<Vec<_>>();
        if possible_pairs.len() < 2 || possible_pairs.len() > 16 {
            continue;
        }
        let base = fullerene_graph(atom_count, parent_bonds, false)?;
        let mut candidates = Vec::<(Vec<usize>, Vec<[usize; 2]>)>::new();
        let subset_count = 1usize << possible_pairs.len();
        let complete_mask = subset_count - 1;
        let masks = std::iter::once(complete_mask)
            .chain((1..complete_mask).rev())
            .collect::<Vec<_>>();
        for mask in masks {
            let bridge_count = mask.count_ones() as usize;
            if bridge_count < 2
                || graph.atoms.len() < bridge_count * 2
                || graph.atoms.len() - bridge_count * 2 >= atom_count
            {
                continue;
            }
            let selected = possible_pairs
                .iter()
                .enumerate()
                .filter_map(|(bit, pair)| ((mask >> bit) & 1 == 1).then_some(pair))
                .collect::<Vec<_>>();
            let inserted = selected
                .iter()
                .flat_map(|pair| pair.iter().cloned())
                .collect::<HashSet<_>>();
            let mut endpoint_ids = Vec::new();
            let mut valid = true;
            for pair in &selected {
                let endpoints = pair
                    .iter()
                    .map(|id| {
                        graph_neighbors(graph, id)
                            .into_iter()
                            .filter(|neighbor| !inserted.contains(neighbor))
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>();
                if endpoints.iter().any(|items| items.len() != 1)
                    || endpoints[0][0] == endpoints[1][0]
                {
                    valid = false;
                    break;
                }
                endpoint_ids.push([endpoints[0][0].clone(), endpoints[1][0].clone()]);
            }
            if !valid {
                continue;
            }
            let mut recovered = graph.clone();
            remove_atoms(
                &mut recovered,
                &inserted.iter().map(String::as_str).collect::<Vec<_>>(),
            )?;
            if recovered.atoms.is_empty() || recovered.atoms.len() >= atom_count {
                continue;
            }
            let recovered_index = recovered
                .atoms
                .iter()
                .enumerate()
                .map(|(index, atom)| (atom.id.as_str(), index))
                .collect::<HashMap<_, _>>();
            let recovered_adjacency = graph_adjacency(&recovered);
            let parent_rings = fullerene_five_six_membered_rings(pin_base);
            for mapping in induced_c60_assignments(&recovered, &base)? {
                if !mapping_meets_fullerene_pin_threshold(
                    &recovered,
                    &mapping,
                    &recovered_adjacency,
                    &parent_rings,
                    pin_base,
                ) {
                    continue;
                }
                let retained = mapping.iter().copied().collect::<HashSet<_>>();
                let nor = (0..atom_count)
                    .filter(|parent| !retained.contains(parent))
                    .map(|parent| parent + 1)
                    .collect::<Vec<_>>();
                if nor.is_empty() {
                    continue;
                }
                let mut bridges = endpoint_ids
                    .iter()
                    .map(|pair| {
                        let mut locants = [
                            mapping[recovered_index[pair[0].as_str()]] + 1,
                            mapping[recovered_index[pair[1].as_str()]] + 1,
                        ];
                        locants.sort_unstable();
                        locants
                    })
                    .collect::<Vec<_>>();
                bridges.sort_unstable();
                let mut ids = recovered
                    .atoms
                    .iter()
                    .enumerate()
                    .map(|(actual, atom)| (format!("a{}", mapping[actual] + 1), atom.id.clone()))
                    .collect::<HashMap<_, _>>();
                let mut actual_bridges = HashMap::<[usize; 2], [String; 2]>::new();
                for (pair, endpoints) in selected.iter().zip(&endpoint_ids) {
                    let endpoint_locants = [
                        mapping[recovered_index[endpoints[0].as_str()]] + 1,
                        mapping[recovered_index[endpoints[1].as_str()]] + 1,
                    ];
                    let mut key = endpoint_locants;
                    key.sort_unstable();
                    let oriented = if endpoint_locants[0] > endpoint_locants[1] {
                        [pair[0].clone(), pair[1].clone()]
                    } else {
                        [pair[1].clone(), pair[0].clone()]
                    };
                    actual_bridges.insert(key, oriented);
                }
                for (index, pair) in bridges.iter().enumerate() {
                    let Some(oriented) = actual_bridges.get(pair) else {
                        continue;
                    };
                    ids.insert(format!("bridge{}_1", index + 1), oriented[0].clone());
                    ids.insert(format!("bridge{}_2", index + 1), oriented[1].clone());
                }
                if p276_repeated_etheno_nor_graph(atom_count, parent_bonds, &bridges, &nor)
                    .is_ok_and(|candidate| p276_exact_match_under_ids(&candidate, graph, &ids))
                {
                    candidates.push((nor, bridges));
                }
            }
            // P-25.4.3/P-27.6.2: identical recognizable bridges are grouped
            // together. If every isolated CH=CH bridge candidate gives an
            // exact numbered-parent reconstruction, do not reclassify a
            // proper subset of those same components as cage atoms.
            if mask == complete_mask && !candidates.is_empty() {
                break;
            }
        }
        candidates.sort();
        candidates.dedup();
        if let Some((nor, bridges)) = candidates.into_iter().next() {
            let multiplier = basic_numerical_term(bridges.len()).map_err(invalid)?;
            return Ok(format!(
                "{}-{multiplier}etheno-{}{parent_suffix}",
                bridges
                    .iter()
                    .map(|pair| format!("{},{}", pair[0], pair[1]))
                    .collect::<Vec<_>>()
                    .join(":"),
                render_c60_nor_operation(&nor)?
            ));
        }
        let _ = parent_label;
    }
    Err(unsupported_modified(
        "P-27.6.2 graph is not a repeated etheno bridge/nor fullerene",
    ))
}

fn parse_generic_p276_simple_bridge(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.6.2, PDF pp. 286-287: a bridge between nonadjacent fullerene
    // atoms uses an established bridge prefix. Bridge numbering starts after
    // the highest parent locant, beside the higher attachment locant.
    let (body, atoms, bonds) = if let Some(body) = name.strip_suffix("(C60-Ih)[5,6]fullerene") {
        (body, 60, C60_BONDS)
    } else if let Some(body) = name.strip_suffix("(C70-D5h(6))[5,6]fullerene") {
        (body, 70, C70_BONDS)
    } else {
        return Err(unsupported_modified(name));
    };
    let (locants, term) = body
        .split_once('-')
        .ok_or_else(|| unsupported_modified(name))?;
    let (left, right) = parse_fullerene_pair(locants)?;
    if bonds
        .iter()
        .any(|(a, b, _)| (*a == left && *b == right) || (*a == right && *b == left))
    {
        return Err(invalid(
            "P-27.6.2 bridge endpoints must be nonadjacent fullerene atoms".into(),
        ));
    }
    let fragment = p276_simple_bridge_fragment(term).ok_or_else(|| unsupported_modified(name))?;
    if preferred_p25_bridge_prefix(&fragment).map_err(invalid)? != term {
        return Err(invalid(
            "P-27.6.2 bridge prefix is not the preferred P-25.4 form".into(),
        ));
    }
    let mut graph = fullerene_graph(atoms, bonds, false)?;
    let mut path = vec![format!("a{right}")];
    let mut excluded = vec![format!("a{left}"), format!("a{right}")];
    for (offset, atom) in fragment.atoms.iter().enumerate() {
        let id = format!("a{}", atoms + offset + 1);
        push_atom(&mut graph, &id, atom.atomic_number, atom.hydrogens);
        excluded.push(id.clone());
        path.push(id);
    }
    path.push(format!("a{left}"));
    let refs = path.iter().map(String::as_str).collect::<Vec<_>>();
    add_path(&mut graph, &refs)?;
    assign_kekule_matching(&mut graph, &excluded)?;
    for bond in &fragment.bonds {
        set_bond_kind(
            &mut graph,
            &format!("a{}", atoms + bond.atoms[0] + 1),
            &format!("a{}", atoms + bond.atoms[1] + 1),
            match bond.order {
                1 => BondKind::Single,
                2 => BondKind::Double,
                3 => BondKind::Triple,
                _ => unreachable!("validated P-25 bridge bond order"),
            },
        )?;
    }
    for (offset, atom) in fragment.atoms.iter().enumerate() {
        graph
            .atoms
            .iter_mut()
            .find(|candidate| candidate.id == format!("a{}", atoms + offset + 1))
            .expect("P-27.6.2 bridge atom was inserted")
            .implicit_hydrogens = atom.hydrogens;
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    let canonical_name = name_generic_p276_simple_bridge(&graph)?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.6.2 simple bridge; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions(name),
    })
}

fn name_generic_p276_simple_bridge(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-27.6.2/P-25.4.2.1: remove one acyclic degree-two simple bridge,
    // recover the fullerene parent, compare the attachment pair under parent
    // symmetry, number from the higher parent locant, and cite the
    // established hydrocarbon or homogeneous-heteroatom bridge prefix.
    for (parent_atoms, parent_bonds, parent_suffix) in [
        (60, C60_BONDS, "(C60-Ih)[5,6]fullerene"),
        (70, C70_BONDS, "(C70-D5h(6))[5,6]fullerene"),
    ] {
        let bridge_atoms = graph.atoms.len().saturating_sub(parent_atoms);
        if bridge_atoms == 0 || bridge_atoms > 10 {
            continue;
        }
        let hetero_inserted = graph
            .atoms
            .iter()
            .filter(|atom| {
                atom.atomic_number != 6
                    && atom.formal_charge == 0
                    && atom.radical == RadicalState::None
                    && graph_neighbors(graph, &atom.id).len() == 2
            })
            .map(|atom| atom.id.clone())
            .collect::<std::collections::HashSet<_>>();
        let inserted = if hetero_inserted.len() == bridge_atoms {
            hetero_inserted
        } else {
            graph
                .atoms
                .iter()
                .filter(|atom| {
                    atom.atomic_number == 6
                        && atom.formal_charge == 0
                        && atom.radical == RadicalState::None
                        && matches!(atom.implicit_hydrogens, 1 | 2)
                        && graph_neighbors(graph, &atom.id).len() == 2
                })
                .map(|atom| atom.id.clone())
                .collect::<std::collections::HashSet<_>>()
        };
        if inserted.len() != bridge_atoms {
            continue;
        }
        let mut endpoints = inserted
            .iter()
            .flat_map(|id| graph_neighbors(graph, id))
            .filter(|neighbor| !inserted.contains(neighbor))
            .collect::<Vec<_>>();
        endpoints.sort();
        endpoints.dedup();
        if endpoints.len() != 2 {
            continue;
        }
        let internal_edges = graph
            .bonds
            .iter()
            .filter(|bond| inserted.contains(&bond.atoms[0]) && inserted.contains(&bond.atoms[1]))
            .count();
        if internal_edges + 1 != bridge_atoms {
            continue;
        }
        let mut recovered = graph.clone();
        let refs = inserted.iter().map(String::as_str).collect::<Vec<_>>();
        remove_atoms(&mut recovered, &refs)?;
        if recovered.atoms.len() != parent_atoms || recovered.bonds.len() != parent_bonds.len() {
            continue;
        }
        if recovered.bonds.iter().any(|bond| {
            (bond.atoms[0] == endpoints[0] && bond.atoms[1] == endpoints[1])
                || (bond.atoms[0] == endpoints[1] && bond.atoms[1] == endpoints[0])
        }) {
            continue;
        }
        let base = fullerene_graph(parent_atoms, parent_bonds, false)?;
        let mappings = fullerene_parent_assignments(parent_atoms, &base, &recovered)?;
        let recovered_index = recovered
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (atom.id.as_str(), index))
            .collect::<std::collections::HashMap<_, _>>();
        let mut candidates = Vec::new();
        for mapping in mappings {
            let mut endpoint_locants = endpoints
                .iter()
                .map(|endpoint| {
                    let actual = recovered_index[endpoint.as_str()];
                    let locant = mapping
                        .iter()
                        .position(|mapped| *mapped == actual)
                        .expect("fullerene mapping contains bridge endpoint")
                        + 1;
                    (endpoint.as_str(), locant)
                })
                .collect::<Vec<_>>();
            endpoint_locants.sort_by_key(|(_, locant)| *locant);
            let higher_endpoint = endpoint_locants[1].0;
            let Some(start) = inserted.iter().find(|id| {
                graph_neighbors(graph, id)
                    .iter()
                    .any(|neighbor| neighbor == higher_endpoint)
            }) else {
                continue;
            };
            let mut ordered_ids = Vec::with_capacity(bridge_atoms);
            let mut previous = None::<String>;
            let mut current = Some(start.clone());
            while let Some(id) = current {
                ordered_ids.push(id.clone());
                let next = graph_neighbors(graph, &id).into_iter().find(|neighbor| {
                    inserted.contains(neighbor) && Some(neighbor) != previous.as_ref()
                });
                previous = Some(id);
                current = next;
            }
            if ordered_ids.len() != bridge_atoms {
                continue;
            }
            let fragment = P25BridgeFragment {
                atoms: ordered_ids
                    .iter()
                    .map(|id| {
                        let atom = graph
                            .atoms
                            .iter()
                            .find(|atom| atom.id == *id)
                            .expect("bridge path id came from an atom");
                        P25BridgeFragmentAtom {
                            atomic_number: atom.atomic_number,
                            hydrogens: atom.implicit_hydrogens,
                        }
                    })
                    .collect(),
                bonds: ordered_ids
                    .windows(2)
                    .enumerate()
                    .map(|(index, pair)| {
                        let bond = graph
                            .bonds
                            .iter()
                            .find(|bond| {
                                bond.atoms.contains(&pair[0]) && bond.atoms.contains(&pair[1])
                            })
                            .expect("ordered bridge path contains its internal bond");
                        P25BridgeFragmentBond {
                            atoms: [index, index + 1],
                            order: match bond.kind {
                                BondKind::Single => 1,
                                BondKind::Double => 2,
                                BondKind::Triple => 3,
                                _ => 0,
                            },
                        }
                    })
                    .collect(),
                attachments: vec![
                    P25BridgeAttachment { atom: 0, order: 1 },
                    P25BridgeAttachment {
                        atom: bridge_atoms - 1,
                        order: 1,
                    },
                ],
            };
            let Ok(term) = preferred_p25_bridge_prefix(&fragment) else {
                continue;
            };
            // P-25.4.4/P-27.6.2 number the bridge from the end beside the
            // higher fullerene locant. Requiring the parser's oriented
            // fragment prevents a reversed unsymmetrical bridge from being
            // silently given the same internal multiple-bond locant.
            if p276_simple_bridge_fragment(&term).as_ref() != Some(&fragment) {
                continue;
            }
            candidates.push((vec![endpoint_locants[0].1, endpoint_locants[1].1], term));
        }
        candidates.sort();
        let (pair, term) = candidates
            .into_iter()
            .next()
            .ok_or_else(|| unsupported_modified("bridge parent is not a known fullerene"))?;
        return Ok(format!("{},{}-{term}{parent_suffix}", pair[0], pair[1]));
    }
    Err(unsupported_modified(
        "P-27.6.2 graph is not a supported simple P-25.4 bridge",
    ))
}

fn parse_generic_p276_three_member_fusion(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    if name.starts_with("[1,3]dioxolo[") {
        return parse_generic_p276_dioxolo_fusion(name);
    }
    // P-27.6.1, PDF pp. 284-286: a fused organic three-membered ring shares
    // an adjacent fullerene atom pair. Fullerene locants remain unprimed;
    // the organic component retains its own primed numbering.
    let (body, atoms, bonds, _parent_suffix) =
        if let Some(body) = name.strip_suffix("(C60-Ih)[5,6]fullerene") {
            (body, 60, C60_BONDS, "(C60-Ih)[5,6]fullerene")
        } else if let Some(body) = name.strip_suffix("(C70-D5h(6))[5,6]fullerene") {
            (body, 70, C70_BONDS, "(C70-D5h(6))[5,6]fullerene")
        } else {
            return Err(unsupported_modified(name));
        };
    let (element, pairs) = if let Some((hydrogen, fusion)) = body.split_once("-cyclopropa[") {
        let pairs = fusion
            .strip_suffix(']')
            .ok_or_else(|| invalid("P-27.6.1 cyclopropa fusion bracket is unclosed".into()))?
            .split(':')
            .map(parse_fullerene_pair)
            .collect::<Result<Vec<_>, _>>()?;
        if pairs.len() != 1 || hydrogen != "3′H" {
            return Err(invalid(
                "P-27.6.1 singular cyclopropa requires one 3′H descriptor".into(),
            ));
        }
        (6, pairs)
    } else if let Some((hydrogen, rest)) = body.split_once('-') {
        let (term, fusion) = rest
            .split_once('[')
            .ok_or_else(|| unsupported_modified(name))?;
        let multiplier = term
            .strip_suffix("cyclopropa")
            .ok_or_else(|| unsupported_modified(name))?;
        let count = parse_basic_numerical_term(multiplier).map_err(invalid)?;
        let pairs = fusion
            .strip_suffix(']')
            .ok_or_else(|| invalid("P-27.6.1 cyclopropa fusion bracket is unclosed".into()))?
            .split(':')
            .map(parse_fullerene_pair)
            .collect::<Result<Vec<_>, _>>()?;
        let expected_hydrogen = (1..=count)
            .map(|index| format!("3{}H", prime_marks(index)))
            .collect::<Vec<_>>()
            .join(",");
        if count < 2 || pairs.len() != count || hydrogen != expected_hydrogen {
            return Err(invalid(
                "P-27.6.1 cyclopropa multiplier, primes, and fusion pairs disagree".into(),
            ));
        }
        (6, pairs)
    } else if body.starts_with("oxireno[") || body.contains("(oxireno)[") {
        let (count, rest) = if let Some(rest) = body.strip_prefix("oxireno[") {
            (1, rest)
        } else {
            let (multiplier, rest) = body
                .split_once("(oxireno)[")
                .ok_or_else(|| unsupported_modified(name))?;
            let count = parse_complex_numerical_term(multiplier).map_err(invalid)?;
            if count < 2 {
                return Err(invalid(
                    "P-27.6.1 one oxireno component does not use a multiplicative prefix".into(),
                ));
            }
            (count, rest)
        };
        let descriptors = rest
            .strip_suffix(']')
            .ok_or_else(|| invalid("P-27.6.1 oxireno fusion bracket is unclosed".into()))?
            .split(';')
            .collect::<Vec<_>>();
        if descriptors.len() != count {
            return Err(invalid(
                "P-27.6.1 oxireno multiplier and fusion descriptor count disagree".into(),
            ));
        }
        let pairs = descriptors
            .iter()
            .enumerate()
            .map(|(index, descriptor)| {
                let (organic, fullerene) = descriptor
                    .split_once(':')
                    .ok_or_else(|| invalid("P-27.6.1 oxireno descriptor lacks colon".into()))?;
                let prime = prime_marks(index + 1);
                if organic != format!("2{prime},3{prime}") {
                    return Err(invalid(
                        "P-27.6.1 oxireno primes do not follow component order".into(),
                    ));
                }
                parse_fullerene_pair(fullerene)
            })
            .collect::<Result<Vec<_>, _>>()?;
        (8, pairs)
    } else {
        return Err(unsupported_modified(name));
    };
    let graph = p276_three_member_fusion_graph(atoms, bonds, element, &pairs)?;
    let canonical_name = name_generic_p276_three_member_fusion(&graph)?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.6.1 three-membered fusion; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions(name),
    })
}

fn p276_three_member_fusion_graph(
    atoms: usize,
    bonds: &[(usize, usize, u8)],
    element: u8,
    pairs: &[(usize, usize)],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = fullerene_graph(atoms, bonds, false)?;
    let mut excluded = Vec::new();
    let mut forbidden = Vec::new();
    for (index, (left, right)) in pairs.iter().enumerate() {
        if !bonds
            .iter()
            .any(|(a, b, _)| (*a == *left && *b == *right) || (*a == *right && *b == *left))
        {
            return Err(invalid(
                "P-27.6.1 fusion pair is not an adjacent fullerene bond".into(),
            ));
        }
        let id = format!("fusion{}", index + 1);
        push_atom(&mut graph, &id, element, u8::from(element == 6) * 2);
        add_single_bond(&mut graph, &format!("a{left}"), &id)?;
        add_single_bond(&mut graph, &id, &format!("a{right}"))?;
        excluded.extend([format!("a{left}"), format!("a{right}"), id]);
        forbidden.push([format!("a{left}"), format!("a{right}")]);
    }
    assign_kekule_matching_avoiding(&mut graph, &excluded, &forbidden)?;
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn parse_fullerene_pair(value: &str) -> Result<(usize, usize), NamingFailure> {
    let (left, right) = value
        .split_once(',')
        .ok_or_else(|| invalid("P-27.6.1 fusion pair requires two locants".into()))?;
    let mut pair = [
        left.parse::<usize>()
            .map_err(|error| invalid(error.to_string()))?,
        right
            .parse::<usize>()
            .map_err(|error| invalid(error.to_string()))?,
    ];
    pair.sort_unstable();
    Ok((pair[0], pair[1]))
}

fn prime_marks(index: usize) -> String {
    match index {
        1 => "′".into(),
        2 => "″".into(),
        3 => "‴".into(),
        4 => "⁗".into(),
        _ => {
            // P-16.9.6, PDF p. 93: long prime strings are grouped in
            // threes, separated by a space. This keeps repeated fullerene
            // fusion components auditable beyond the old four-component
            // hard stop.
            let full = index / 3;
            let remainder = index % 3;
            let mut groups = vec!["′′′".to_owned(); full];
            if remainder > 0 {
                groups.push("′".repeat(remainder));
            }
            groups.join(" ")
        }
    }
}

fn name_generic_p276_three_member_fusion(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    if let Ok(name) = name_generic_p276_dioxolo_fusion(graph) {
        return Ok(name);
    }
    // P-27.6.1, PDF pp. 284-286: identify homogeneous three-membered fused
    // components, recover the intact fullerene topology, and assign component
    // primes by increasing lower fullerene fusion locant.
    for (parent_atoms, parent_bonds, parent_suffix) in [
        (60, C60_BONDS, "(C60-Ih)[5,6]fullerene"),
        (70, C70_BONDS, "(C70-D5h(6))[5,6]fullerene"),
    ] {
        if graph.atoms.len() <= parent_atoms {
            continue;
        }
        let added = graph
            .atoms
            .iter()
            .enumerate()
            .filter(|(_, atom)| {
                matches!(
                    (atom.atomic_number, atom.implicit_hydrogens),
                    (6, 2) | (8, 0)
                ) && atom.formal_charge == 0
                    && atom.radical == RadicalState::None
                    && graph_neighbors(graph, &atom.id).len() == 2
            })
            .map(|(index, _)| index)
            .collect::<Vec<_>>();
        if added.len() != graph.atoms.len() - parent_atoms || added.is_empty() {
            continue;
        }
        let element = graph.atoms[added[0]].atomic_number;
        if added
            .iter()
            .any(|index| graph.atoms[*index].atomic_number != element)
        {
            continue;
        }
        let added_ids = added
            .iter()
            .map(|index| graph.atoms[*index].id.as_str())
            .collect::<std::collections::HashSet<_>>();
        if graph.bonds.iter().any(|bond| {
            added_ids.contains(bond.atoms[0].as_str()) && added_ids.contains(bond.atoms[1].as_str())
        }) {
            continue;
        }
        let mut recovered = graph.clone();
        let ids = added
            .iter()
            .map(|index| graph.atoms[*index].id.as_str())
            .collect::<Vec<_>>();
        let endpoint_ids = added
            .iter()
            .map(|index| graph_neighbors(graph, &graph.atoms[*index].id))
            .collect::<Vec<_>>();
        remove_atoms(&mut recovered, &ids)?;
        if recovered.atoms.len() != parent_atoms || recovered.bonds.len() != parent_bonds.len() {
            continue;
        }
        let base = fullerene_graph(parent_atoms, parent_bonds, false)?;
        // P-27.6.1: retain the parent's bonding pattern when it distinguishes
        // systematic fullerene environments. Fall back to cage topology only
        // when fusion has forced a different Kekule realization.
        let mappings = match isomorphism_assignments(&base, &recovered) {
            Ok(mappings) if !mappings.is_empty() => mappings,
            _ => {
                let mut topology = recovered.clone();
                for bond in &mut topology.bonds {
                    bond.kind = BondKind::Single;
                }
                let mut base_topology = base;
                for bond in &mut base_topology.bonds {
                    bond.kind = BondKind::Single;
                }
                isomorphism_assignments(&base_topology, &topology).map_err(invalid)?
            }
        };
        let recovered_index = recovered
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (atom.id.as_str(), index))
            .collect::<std::collections::HashMap<_, _>>();
        let mut candidates = mappings
            .into_iter()
            .filter_map(|mapping| {
                let mut pairs = endpoint_ids
                    .iter()
                    .map(|endpoints| {
                        let mut pair = endpoints
                            .iter()
                            .map(|endpoint| {
                                let actual = recovered_index[endpoint.as_str()];
                                mapping
                                    .iter()
                                    .position(|mapped| *mapped == actual)
                                    .expect("fullerene mapping contains fusion endpoint")
                                    + 1
                            })
                            .collect::<Vec<_>>();
                        pair.sort_unstable();
                        pair
                    })
                    .collect::<Vec<_>>();
                pairs.sort();
                p276_three_member_fusion_graph(
                    parent_atoms,
                    parent_bonds,
                    element,
                    &pairs
                        .iter()
                        .map(|pair| (pair[0], pair[1]))
                        .collect::<Vec<_>>(),
                )
                .ok()
                .and_then(|candidate| {
                    fullerene_graphs_exact_match(&candidate, graph)
                        .ok()
                        .filter(|matches| *matches)
                })
                .map(|_| pairs)
            })
            .collect::<Vec<_>>();
        candidates.sort();
        let pairs = candidates
            .into_iter()
            .next()
            .ok_or_else(|| unsupported_modified("fused parent is not a known fullerene"))?;
        if pairs.iter().any(|pair| {
            !parent_bonds.iter().any(|(left, right, _)| {
                (*left == pair[0] && *right == pair[1]) || (*left == pair[1] && *right == pair[0])
            })
        }) {
            continue;
        }
        if element == 6 {
            let hydrogen = (1..=pairs.len())
                .map(|index| format!("3{}H", prime_marks(index)))
                .collect::<Vec<_>>()
                .join(",");
            let multiplier = if pairs.len() == 1 {
                String::new()
            } else {
                basic_numerical_term(pairs.len()).map_err(invalid)?
            };
            let locants = pairs
                .iter()
                .map(|pair| format!("{},{}", pair[0], pair[1]))
                .collect::<Vec<_>>()
                .join(":");
            return Ok(format!(
                "{hydrogen}-{multiplier}cyclopropa[{locants}]{parent_suffix}"
            ));
        }
        if element == 8 {
            let descriptors = pairs
                .iter()
                .enumerate()
                .map(|(index, pair)| {
                    let prime = prime_marks(index + 1);
                    format!("2{prime},3{prime}:{},{}", pair[0], pair[1])
                })
                .collect::<Vec<_>>()
                .join(";");
            if pairs.len() == 1 {
                return Ok(format!("oxireno[{descriptors}]{parent_suffix}"));
            }
            return Ok(format!(
                "{}(oxireno)[{descriptors}]{parent_suffix}",
                complex_numerical_term(pairs.len()).map_err(invalid)?
            ));
        }
    }
    Err(unsupported_modified(
        "P-27.6.1 graph is not a supported homogeneous three-membered fusion",
    ))
}

fn parse_generic_p276_dioxolo_fusion(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.6.1, PDF pp. 284-285: the nonfullerene component is cited as a
    // fusion prefix, retains its primed locants, and precedes the unprimed
    // fullerene locants in the bracket descriptor.  The fusion bond is
    // always single.  This is a structural rule, not a registration of the
    // printed 1,9 example.
    let (body, atom_count, parent_bonds, parent_suffix) =
        if let Some(body) = name.strip_suffix("(C60-Ih)[5,6]fullerene") {
            (body, 60, C60_BONDS, "(C60-Ih)[5,6]fullerene")
        } else if let Some(body) = name.strip_suffix("(C70-D5h(6))[5,6]fullerene") {
            (body, 70, C70_BONDS, "(C70-D5h(6))[5,6]fullerene")
        } else {
            return Err(unsupported_modified(name));
        };
    let descriptor = body
        .strip_prefix("[1,3]dioxolo[4′,5′:")
        .and_then(|value| value.strip_suffix(']'))
        .ok_or_else(|| {
            invalid(
                "P-27.6.1 [1,3]dioxolo fusion requires the retained 4′,5′ component locants".into(),
            )
        })?;
    let pair = parse_fullerene_pair(descriptor)?;
    let graph = p276_dioxolo_fusion_graph(atom_count, parent_bonds, pair)?;
    let canonical_name = name_generic_p276_dioxolo_fusion(&graph)?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.6.1 dioxolo fusion; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name: format!("[1,3]dioxolo[4′,5′:{},{}]{parent_suffix}", pair.0, pair.1),
        decisions: modified_decisions("dioxolo fusion"),
    })
}

fn p276_dioxolo_fusion_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    pair: (usize, usize),
) -> Result<ChemicalGraphV1, NamingFailure> {
    if pair.0 == 0
        || pair.1 > atom_count
        || !parent_bonds.iter().any(|(left, right, _)| {
            (*left == pair.0 && *right == pair.1) || (*left == pair.1 && *right == pair.0)
        })
    {
        return Err(invalid(
            "P-27.6.1 dioxolo fusion locants must denote an adjacent fullerene bond".into(),
        ));
    }
    let mut graph = fullerene_graph(atom_count, parent_bonds, false)?;
    let oxygen_left = format!("a{}", atom_count + 1);
    let methylene = format!("a{}", atom_count + 2);
    let oxygen_right = format!("a{}", atom_count + 3);
    push_atom(&mut graph, &oxygen_left, 8, 0);
    push_atom(&mut graph, &methylene, 6, 2);
    push_atom(&mut graph, &oxygen_right, 8, 0);
    add_path(
        &mut graph,
        &[
            &format!("a{}", pair.0),
            &oxygen_left,
            &methylene,
            &oxygen_right,
            &format!("a{}", pair.1),
        ],
    )?;
    let excluded = vec![
        format!("a{}", pair.0),
        format!("a{}", pair.1),
        oxygen_left,
        methylene,
        oxygen_right,
    ];
    let forbidden = vec![[format!("a{}", pair.0), format!("a{}", pair.1)]];
    assign_kekule_matching_avoiding(&mut graph, &excluded, &forbidden)?;
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn name_generic_p276_dioxolo_fusion(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-27.6.1, PDF p. 285: recognize the O-CH2-O remainder of a fused
    // [1,3]dioxole, recover every symmetry-equivalent numbered fullerene
    // parent, then choose the lowest fullerene fusion-locant pair.
    for (parent_atoms, parent_bonds, parent_suffix) in [
        (60, C60_BONDS, "(C60-Ih)[5,6]fullerene"),
        (70, C70_BONDS, "(C70-D5h(6))[5,6]fullerene"),
    ] {
        if graph.atoms.len() != parent_atoms + 3 {
            continue;
        }
        let degrees = graph
            .atoms
            .iter()
            .map(|atom| graph_neighbors(graph, &atom.id).len())
            .collect::<Vec<_>>();
        let cage = graph
            .atoms
            .iter()
            .enumerate()
            .filter_map(|(index, atom)| {
                (atom.atomic_number == 6 && degrees[index] >= 3).then_some(index)
            })
            .collect::<Vec<_>>();
        if cage.len() != parent_atoms {
            continue;
        }
        let cage_set = cage.iter().copied().collect::<HashSet<_>>();
        let added = (0..graph.atoms.len())
            .filter(|index| !cage_set.contains(index))
            .collect::<Vec<_>>();
        let added_signature = added
            .iter()
            .map(|index| (graph.atoms[*index].atomic_number, degrees[*index]))
            .collect::<Vec<_>>();
        if added_signature
            .iter()
            .filter(|value| **value == (8, 2))
            .count()
            != 2
            || added_signature
                .iter()
                .filter(|value| **value == (6, 2))
                .count()
                != 1
        {
            continue;
        }
        let central = *added
            .iter()
            .find(|index| graph.atoms[**index].atomic_number == 6)
            .expect("dioxolo signature has one carbon");
        let oxygens = added
            .iter()
            .copied()
            .filter(|index| graph.atoms[*index].atomic_number == 8)
            .collect::<Vec<_>>();
        let central_id = graph.atoms[central].id.as_str();
        if oxygens.iter().any(|oxygen| {
            !graph.bonds.iter().any(|bond| {
                bond.kind == BondKind::Single
                    && bond.atoms.contains(&graph.atoms[*oxygen].id)
                    && bond.atoms.iter().any(|id| id == central_id)
            })
        }) {
            continue;
        }
        let indices = graph
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (atom.id.as_str(), index))
            .collect::<HashMap<_, _>>();
        let endpoints = oxygens
            .iter()
            .map(|oxygen| {
                graph_neighbors(graph, &graph.atoms[*oxygen].id)
                    .into_iter()
                    .filter_map(|id| {
                        let index = indices[id.as_str()];
                        cage_set.contains(&index).then_some(index)
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        if endpoints.iter().any(|values| values.len() != 1) || endpoints[0][0] == endpoints[1][0] {
            continue;
        }
        let mut recovered = graph.clone();
        let removed = added
            .iter()
            .map(|index| graph.atoms[*index].id.as_str())
            .collect::<Vec<_>>();
        remove_atoms(&mut recovered, &removed)?;
        let base = fullerene_graph(parent_atoms, parent_bonds, false)?;
        let recovered_indices = recovered
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (atom.id.as_str(), index))
            .collect::<HashMap<_, _>>();
        let actual_endpoints = endpoints
            .iter()
            .map(|values| recovered_indices[graph.atoms[values[0]].id.as_str()])
            .collect::<Vec<_>>();
        let mut candidates = Vec::new();
        for mapping in fullerene_parent_assignments(parent_atoms, &base, &recovered)? {
            let mut pair = [
                mapping
                    .iter()
                    .position(|actual| *actual == actual_endpoints[0])
                    .expect("fullerene assignment contains first dioxolo endpoint")
                    + 1,
                mapping
                    .iter()
                    .position(|actual| *actual == actual_endpoints[1])
                    .expect("fullerene assignment contains second dioxolo endpoint")
                    + 1,
            ];
            pair.sort_unstable();
            let rebuilt =
                p276_dioxolo_fusion_graph(parent_atoms, parent_bonds, (pair[0], pair[1]))?;
            if fullerene_graphs_exact_match(&rebuilt, graph)? {
                candidates.push(pair);
            }
        }
        candidates.sort_unstable();
        candidates.dedup();
        if let Some(pair) = candidates.first() {
            return Ok(format!(
                "[1,3]dioxolo[4′,5′:{},{}]{parent_suffix}",
                pair[0], pair[1]
            ));
        }
    }
    Err(unsupported_modified(
        "P-27.6.1 graph is not a fused [1,3]dioxole/fullerenic parent",
    ))
}

#[derive(Clone)]
struct P276MonocycleComponent {
    parent: String,
    prefix: String,
    graph: ChemicalGraphV1,
}

fn p276_monocycle_components() -> &'static [P276MonocycleComponent] {
    // P-27.6.1 delegates component identity and attached-prefix spelling to
    // P-25. Include ordinary monocyclic hydrocarbons and every executable
    // P-25 named component whose graph is exactly one simple cycle.
    static COMPONENTS: std::sync::OnceLock<Vec<P276MonocycleComponent>> =
        std::sync::OnceLock::new();
    COMPONENTS
        .get_or_init(|| {
            let mut components = Vec::new();
            for name in [
                "cyclopropane",
                "cyclobutane",
                "cyclopentane",
                "benzene",
                "cycloheptane",
                "cyclooctane",
                "cyclononane",
                "cyclodecane",
            ] {
                if let Ok(parsed) = parse_hydrocarbon_name(name)
                    && let Ok(prefix) = attached_fusion_prefix(name)
                {
                    components.push(P276MonocycleComponent {
                        parent: name.into(),
                        prefix,
                        graph: parsed.graph,
                    });
                }
            }
            for name in p25_component_names() {
                if name.contains('H') {
                    continue;
                }
                let Ok(graph) = p25_component_graph(name) else {
                    continue;
                };
                if !is_simple_monocycle(&graph) {
                    continue;
                }
                let Ok(prefix) = attached_fusion_prefix(name) else {
                    continue;
                };
                if components.iter().any(|component| component.parent == name) {
                    continue;
                }
                components.push(P276MonocycleComponent {
                    parent: name.into(),
                    prefix,
                    graph,
                });
            }
            components
        })
        .as_slice()
}

fn is_simple_monocycle(graph: &ChemicalGraphV1) -> bool {
    graph.components.len() == 1
        && graph.atoms.len() >= 3
        && graph.bonds.len() == graph.atoms.len()
        && graph
            .atoms
            .iter()
            .all(|atom| graph_neighbors(graph, &atom.id).len() == 2)
}

fn parse_generic_p276_monocycle_fusion(name: &str) -> Result<P27FullereneParse, NamingFailure> {
    let (mut body, atom_count, parent_bonds) =
        if let Some(body) = name.strip_suffix("(C60-Ih)[5,6]fullerene") {
            (body, 60, C60_BONDS)
        } else if let Some(body) = name.strip_suffix("(C70-D5h(6))[5,6]fullerene") {
            (body, 70, C70_BONDS)
        } else {
            return Err(unsupported_modified(name));
        };
    let mut cited_hydrogen = None;
    if let Some((hydrogen, rest)) = body.split_once("-")
        && let Some(locant) = hydrogen
            .strip_suffix("′H")
            .and_then(|value| value.parse::<usize>().ok())
    {
        cited_hydrogen = Some(locant);
        body = rest;
    }
    let mut matches = Vec::new();
    for component in p276_monocycle_components() {
        let Some(descriptor) = body
            .strip_prefix(&component.prefix)
            .and_then(|value| value.strip_prefix('['))
            .and_then(|value| value.strip_suffix(']'))
        else {
            continue;
        };
        let all_carbon = component
            .graph
            .atoms
            .iter()
            .all(|atom| atom.atomic_number == 6);
        let (organic_pair, fullerene_text) = if all_carbon {
            ((1, 2), descriptor)
        } else {
            let (organic, fullerene) = descriptor
                .split_once(':')
                .ok_or_else(|| invalid("P-27.6.1 fusion descriptor lacks a colon".into()))?;
            (parse_primed_component_pair(organic)?, fullerene)
        };
        let fullerene_pair = parse_fullerene_pair(fullerene_text)?;
        let expected_hydrogen = p276_component_indicated_hydrogen(&component.graph, organic_pair)?;
        if cited_hydrogen != expected_hydrogen {
            continue;
        }
        if let Ok(graph) = p276_monocycle_fusion_graph(
            atom_count,
            parent_bonds,
            &component.graph,
            organic_pair,
            fullerene_pair,
            expected_hydrogen,
        ) {
            matches.push(graph);
        }
    }
    if matches.len() != 1 {
        return Err(unsupported_modified(
            "P-27.6.1 name does not identify one supported monocyclic fusion component",
        ));
    }
    let graph = matches.remove(0);
    let canonical_name = name_generic_p276_monocycle_fusion(&graph)?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.6.1 monocycle fusion; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions("monocyclic fusion"),
    })
}

fn parse_primed_component_pair(value: &str) -> Result<(usize, usize), NamingFailure> {
    let unprimed = value.replace('′', "");
    parse_fullerene_pair(&unprimed)
}

fn p276_component_indicated_hydrogen(
    component: &ChemicalGraphV1,
    shared: (usize, usize),
) -> Result<Option<usize>, NamingFailure> {
    let shared_ids = [format!("a{}", shared.0), format!("a{}", shared.1)];
    if shared_ids
        .iter()
        .any(|id| !component.atoms.iter().any(|atom| atom.id == *id))
        || !component
            .bonds
            .iter()
            .any(|bond| bond.atoms.contains(&shared_ids[0]) && bond.atoms.contains(&shared_ids[1]))
    {
        return Err(invalid(
            "P-27.6.1 component fusion locants are not an adjacent bond".into(),
        ));
    }
    let remaining = component.atoms.len() - 2;
    Ok((remaining % 2 == 1).then(|| {
        component
            .atoms
            .iter()
            .filter_map(|atom| {
                (!shared_ids.contains(&atom.id))
                    .then(|| atom.id.strip_prefix('a')?.parse::<usize>().ok())
                    .flatten()
            })
            .min()
            .expect("odd simple-cycle remainder has an atom")
    }))
}

fn p276_monocycle_fusion_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    component: &ChemicalGraphV1,
    organic_pair: (usize, usize),
    fullerene_pair: (usize, usize),
    indicated_hydrogen: Option<usize>,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if !is_simple_monocycle(component)
        || !parent_bonds.iter().any(|(left, right, _)| {
            (*left == fullerene_pair.0 && *right == fullerene_pair.1)
                || (*left == fullerene_pair.1 && *right == fullerene_pair.0)
        })
    {
        return Err(invalid(
            "P-27.6.1 fusion requires adjacent component and fullerene pairs".into(),
        ));
    }
    let shared = [
        format!("a{}", organic_pair.0),
        format!("a{}", organic_pair.1),
    ];
    let component_atoms = component
        .atoms
        .iter()
        .map(|atom| (atom.id.as_str(), atom))
        .collect::<HashMap<_, _>>();
    if shared.iter().any(|id| {
        component_atoms
            .get(id.as_str())
            .is_none_or(|atom| atom.atomic_number != 6)
    }) {
        return Err(unsupported_modified(
            "P-27.6.1 pristine fullerene fusion currently requires carbon fusion atoms",
        ));
    }
    let mut graph = fullerene_graph(atom_count, parent_bonds, false)?;
    for bond in &mut graph.bonds {
        bond.kind = BondKind::Single;
    }
    let cage_ids = [
        format!("a{}", fullerene_pair.0),
        format!("a{}", fullerene_pair.1),
    ];
    assign_kekule_matching_avoiding(
        &mut graph,
        &cage_ids,
        &[[cage_ids[0].clone(), cage_ids[1].clone()]],
    )?;

    let prepared = prepared_p276_monocycle_component(component, organic_pair, indicated_hydrogen)?;
    let mapped_id = |id: &str| {
        if id == shared[0] {
            cage_ids[0].clone()
        } else if id == shared[1] {
            cage_ids[1].clone()
        } else {
            format!("fusion-{id}")
        }
    };
    for atom in &prepared.atoms {
        if shared.contains(&atom.id) {
            continue;
        }
        let mut atom = atom.clone();
        atom.id = mapped_id(&atom.id);
        graph.atoms.push(atom);
    }
    for bond in &prepared.bonds {
        if bond.atoms.contains(&shared[0]) && bond.atoms.contains(&shared[1]) {
            continue;
        }
        graph.bonds.push(BondV1 {
            id: format!("fusion-{}", bond.id),
            atoms: [mapped_id(&bond.atoms[0]), mapped_id(&bond.atoms[1])],
            kind: bond.kind,
            dative_direction: bond.dative_direction.clone(),
        });
    }
    for atom in &mut graph.atoms {
        let element = element_from_atomic_number(atom.atomic_number).map_err(invalid)?;
        let bond_order_sum = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom.id))
            .map(|bond| match bond.kind {
                BondKind::Single => Ok(1usize),
                BondKind::Double => Ok(2),
                _ => Err(invalid(
                    "P-27.6.1 fused monocycle requires single/double bonds".into(),
                )),
            })
            .sum::<Result<usize, _>>()?;
        atom.implicit_hydrogens = (standard_bonding_number(element) as usize)
            .checked_sub(bond_order_sum)
            .ok_or_else(|| {
                invalid(format!(
                    "P-27.6.1 fused atom {} exceeds its standard bonding number",
                    atom.id
                ))
            })? as u8;
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn prepared_p276_monocycle_component(
    component: &ChemicalGraphV1,
    organic_pair: (usize, usize),
    indicated_hydrogen: Option<usize>,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let shared = [
        format!("a{}", organic_pair.0),
        format!("a{}", organic_pair.1),
    ];
    let mut prepared = component.clone();
    for bond in &mut prepared.bonds {
        bond.kind = BondKind::Single;
    }
    let mut excluded = shared.to_vec();
    if let Some(locant) = indicated_hydrogen {
        excluded.push(format!("a{locant}"));
    }
    assign_kekule_matching_avoiding(
        &mut prepared,
        &excluded,
        &[[shared[0].clone(), shared[1].clone()]],
    )?;
    Ok(prepared)
}

fn name_generic_p276_monocycle_fusion(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    for (parent_atoms, parent_bonds, parent_suffix) in [
        (60, C60_BONDS, "(C60-Ih)[5,6]fullerene"),
        (70, C70_BONDS, "(C70-D5h(6))[5,6]fullerene"),
    ] {
        let degrees = graph
            .atoms
            .iter()
            .map(|atom| graph_neighbors(graph, &atom.id).len())
            .collect::<Vec<_>>();
        let cage = graph
            .atoms
            .iter()
            .enumerate()
            .filter_map(|(index, atom)| {
                (atom.atomic_number == 6 && degrees[index] >= 3).then_some(index)
            })
            .collect::<Vec<_>>();
        if cage.len() != parent_atoms {
            continue;
        }
        let cage_set = cage.iter().copied().collect::<HashSet<_>>();
        let added = (0..graph.atoms.len())
            .filter(|index| !cage_set.contains(index))
            .collect::<Vec<_>>();
        if added.is_empty() || added.iter().any(|index| degrees[*index] != 2) {
            continue;
        }
        let indices = graph
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (atom.id.as_str(), index))
            .collect::<HashMap<_, _>>();
        let endpoint_indices = added
            .iter()
            .flat_map(|index| graph_neighbors(graph, &graph.atoms[*index].id))
            .filter_map(|id| {
                let index = indices[id.as_str()];
                cage_set.contains(&index).then_some(index)
            })
            .collect::<HashSet<_>>();
        if endpoint_indices.len() != 2 {
            continue;
        }
        let mut recovered = graph.clone();
        let removed = added
            .iter()
            .map(|index| graph.atoms[*index].id.as_str())
            .collect::<Vec<_>>();
        remove_atoms(&mut recovered, &removed)?;
        let base = fullerene_graph(parent_atoms, parent_bonds, false)?;
        let recovered_indices = recovered
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (atom.id.as_str(), index))
            .collect::<HashMap<_, _>>();
        let actual_endpoints = endpoint_indices
            .iter()
            .map(|index| recovered_indices[graph.atoms[*index].id.as_str()])
            .collect::<Vec<_>>();
        let component_size = added.len() + 2;
        // Identify the small organic component before enumerating the highly
        // symmetric fullerene numbering. This changes a components × edges ×
        // 120-cage-automorphisms search into one small-ring comparison plus
        // the necessary cage locant comparison.
        let component_indices = added
            .iter()
            .copied()
            .chain(endpoint_indices.iter().copied())
            .collect::<HashSet<_>>();
        let mut observed_component = ChemicalGraphV1 {
            schema: graph.schema.clone(),
            atoms: graph
                .atoms
                .iter()
                .enumerate()
                .filter_map(|(index, atom)| {
                    component_indices.contains(&index).then(|| {
                        let mut atom = atom.clone();
                        atom.implicit_hydrogens = 0;
                        atom
                    })
                })
                .collect(),
            bonds: graph
                .bonds
                .iter()
                .filter(|bond| {
                    bond.atoms
                        .iter()
                        .all(|id| component_indices.contains(&indices[id.as_str()]))
                })
                .cloned()
                .collect(),
            stereo: Vec::new(),
            components: Vec::new(),
            assumptions: Vec::new(),
        };
        observed_component.components.push(ComponentV1 {
            id: "observed-p276-monocycle".into(),
            atoms: observed_component
                .atoms
                .iter()
                .map(|atom| atom.id.clone())
                .collect(),
            count: 1,
        });
        let endpoint_ids = endpoint_indices
            .iter()
            .map(|index| graph.atoms[*index].id.as_str())
            .collect::<HashSet<_>>();
        for atom in &mut observed_component.atoms {
            if endpoint_ids.contains(atom.id.as_str()) {
                atom.isotope = Some(999);
            }
        }
        let mut component_candidates = Vec::new();
        for component in p276_monocycle_components()
            .iter()
            .filter(|component| component.graph.atoms.len() == component_size)
        {
            for bond in &component.graph.bonds {
                let Some(left) = bond.atoms[0]
                    .strip_prefix('a')
                    .and_then(|value| value.parse::<usize>().ok())
                else {
                    continue;
                };
                let Some(right) = bond.atoms[1]
                    .strip_prefix('a')
                    .and_then(|value| value.parse::<usize>().ok())
                else {
                    continue;
                };
                let organic_pair = (left.min(right), left.max(right));
                let Ok(indicated_hydrogen) =
                    p276_component_indicated_hydrogen(&component.graph, organic_pair)
                else {
                    continue;
                };
                let Ok(mut prepared) = prepared_p276_monocycle_component(
                    &component.graph,
                    organic_pair,
                    indicated_hydrogen,
                ) else {
                    continue;
                };
                for atom in &mut prepared.atoms {
                    atom.implicit_hydrogens = 0;
                    if atom.id == format!("a{}", organic_pair.0)
                        || atom.id == format!("a{}", organic_pair.1)
                    {
                        atom.isotope = Some(999);
                    }
                }
                if prepared
                    .is_isomorphic_to(&observed_component)
                    .map_err(invalid)?
                {
                    component_candidates.push((component, organic_pair, indicated_hydrogen));
                }
            }
        }
        if component_candidates.is_empty() {
            continue;
        }
        let mut candidates = Vec::new();
        let mut cage_patterns = HashMap::<(usize, usize), ChemicalGraphV1>::new();
        for mapping in fullerene_parent_assignments(parent_atoms, &base, &recovered)? {
            let mut fullerene_pair = actual_endpoints
                .iter()
                .map(|actual| {
                    mapping
                        .iter()
                        .position(|mapped| mapped == actual)
                        .expect("fullerene assignment contains fusion endpoint")
                        + 1
                })
                .collect::<Vec<_>>();
            fullerene_pair.sort_unstable();
            for (component, organic_pair, indicated_hydrogen) in &component_candidates {
                let pair = (fullerene_pair[0], fullerene_pair[1]);
                if !cage_patterns.contains_key(&pair) {
                    let mut cage = fullerene_graph(parent_atoms, parent_bonds, false)?;
                    for bond in &mut cage.bonds {
                        bond.kind = BondKind::Single;
                    }
                    let excluded = [format!("a{}", pair.0), format!("a{}", pair.1)];
                    assign_kekule_matching_avoiding(
                        &mut cage,
                        &excluded,
                        &[[excluded[0].clone(), excluded[1].clone()]],
                    )?;
                    cage_patterns.insert(pair, cage);
                }
                if !p276_cage_bond_pattern_matches(
                    cage_patterns.get(&pair).expect("inserted cage pattern"),
                    &recovered,
                    &mapping,
                )? {
                    continue;
                }
                let all_carbon = component
                    .graph
                    .atoms
                    .iter()
                    .all(|atom| atom.atomic_number == 6);
                let organic = if all_carbon {
                    String::new()
                } else {
                    format!("{}′,{}′:", organic_pair.0, organic_pair.1)
                };
                let hydrogen = indicated_hydrogen
                    .map(|locant| format!("{locant}′H-"))
                    .unwrap_or_default();
                let name = format!(
                    "{hydrogen}{}[{organic}{},{}]{parent_suffix}",
                    component.prefix, fullerene_pair[0], fullerene_pair[1]
                );
                candidates.push((*organic_pair, fullerene_pair.clone(), name));
            }
        }
        candidates.sort();
        candidates.dedup();
        if let Some((_, _, name)) = candidates.into_iter().next() {
            return Ok(name);
        }
    }
    Err(unsupported_modified(
        "P-27.6.1 graph is not a supported simple-monocycle fullerene fusion",
    ))
}

fn p276_cage_bond_pattern_matches(
    canonical: &ChemicalGraphV1,
    actual: &ChemicalGraphV1,
    mapping: &[usize],
) -> Result<bool, NamingFailure> {
    let canonical_indices = canonical
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let actual_indices = actual
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let actual_bonds = actual
        .bonds
        .iter()
        .map(|bond| {
            let mut endpoints = [
                actual_indices[bond.atoms[0].as_str()],
                actual_indices[bond.atoms[1].as_str()],
            ];
            endpoints.sort_unstable();
            (endpoints, bond.kind)
        })
        .collect::<Vec<_>>();
    if mapping.len() != canonical.atoms.len() {
        return Err(invalid(
            "P-27.6.1 fullerene assignment has the wrong atom count".into(),
        ));
    }
    Ok(canonical.bonds.iter().all(|bond| {
        let mut endpoints = [
            mapping[canonical_indices[bond.atoms[0].as_str()]],
            mapping[canonical_indices[bond.atoms[1].as_str()]],
        ];
        endpoints.sort_unstable();
        actual_bonds.contains(&(endpoints, bond.kind))
    }))
}

const P276_COMPOSITE_BRIDGE_PREFIX: &str =
    "3′H,3″H-3′,3″-(methanooxymethano[1,4]benzenomethanooxymethano)dicyclopropa-[";

fn parse_generic_p276_composite_dicyclopropa_bridge(
    name: &str,
) -> Result<P27FullereneParse, NamingFailure> {
    // P-27.6.2, PDF p. 287: the final example joins the two identically
    // numbered cyclopropa components through
    // CH2-O-CH2-(1,4-phenylene)-CH2-O-CH2. The two fusion pairs remain the
    // locants of the fullerene parent; primes follow increasing lower
    // fullerene fusion locants under P-27.6.1.
    let (body, atom_count, parent_bonds) =
        if let Some(body) = name.strip_suffix("(C60-Ih)[5,6]fullerene") {
            (body, 60, C60_BONDS)
        } else if let Some(body) = name.strip_suffix("(C70-D5h(6))[5,6]fullerene") {
            (body, 70, C70_BONDS)
        } else {
            return Err(unsupported_modified(name));
        };
    let descriptor = body
        .strip_prefix(P276_COMPOSITE_BRIDGE_PREFIX)
        .and_then(|value| value.strip_suffix(']'))
        .ok_or_else(|| unsupported_modified(name))?;
    let pairs = descriptor
        .split(':')
        .map(parse_fullerene_pair)
        .map(|pair| pair.map(|(left, right)| [left, right]))
        .collect::<Result<Vec<_>, _>>()?;
    if pairs.len() != 2 {
        return Err(invalid(
            "P-27.6.2 composite dicyclopropa bridge requires two fusion pairs".into(),
        ));
    }
    let graph =
        p276_composite_dicyclopropa_bridge_graph(atom_count, parent_bonds, [pairs[0], pairs[1]])?;
    let canonical_name = name_generic_p276_composite_dicyclopropa_bridge(&graph)?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-27.6.2 composite bridge; canonical form is {canonical_name}"
        )));
    }
    Ok(P27FullereneParse {
        graph,
        canonical_name,
        decisions: modified_decisions(name),
    })
}

fn p276_composite_dicyclopropa_bridge_graph(
    atom_count: usize,
    parent_bonds: &[(usize, usize, u8)],
    mut pairs: [[usize; 2]; 2],
) -> Result<ChemicalGraphV1, NamingFailure> {
    for pair in &mut pairs {
        pair.sort_unstable();
    }
    pairs.sort();
    let endpoints = pairs.into_iter().flatten().collect::<Vec<_>>();
    if endpoints
        .iter()
        .any(|locant| *locant == 0 || *locant > atom_count)
        || endpoints.iter().copied().collect::<HashSet<_>>().len() != 4
        || pairs.iter().any(|pair| {
            !parent_bonds.iter().any(|(left, right, _)| {
                (*left == pair[0] && *right == pair[1]) || (*left == pair[1] && *right == pair[0])
            })
        })
    {
        return Err(invalid(
            "P-27.6.2 dicyclopropa locants must be two disjoint adjacent fullerene pairs".into(),
        ));
    }

    let mut graph = fullerene_graph(atom_count, parent_bonds, false)?;
    let apices = [
        format!("bridge-apex-{}", atom_count + 1),
        format!("bridge-apex-{}", atom_count + 2),
    ];
    let mut excluded = endpoints
        .iter()
        .map(|locant| format!("a{locant}"))
        .collect::<Vec<_>>();
    let mut forbidden = Vec::new();
    for (apex, pair) in apices.iter().zip(pairs) {
        push_atom(&mut graph, apex, 6, 1);
        add_single_bond(&mut graph, &format!("a{}", pair[0]), apex)?;
        add_single_bond(&mut graph, apex, &format!("a{}", pair[1]))?;
        excluded.push(apex.clone());
        forbidden.push([format!("a{}", pair[0]), format!("a{}", pair[1])]);
    }

    // P-27.6.2/P-25.4.2: the composite bridge is not an opaque registered
    // name. These atoms are the two oriented methano-oxy-methano arms and
    // the para-phenylene center shown in the source structure.
    let left_arm = [
        "composite-left-methylene-1",
        "composite-left-oxygen",
        "composite-left-methylene-2",
    ];
    let right_arm = [
        "composite-right-methylene-1",
        "composite-right-oxygen",
        "composite-right-methylene-2",
    ];
    for ids in [left_arm, right_arm] {
        push_atom(&mut graph, ids[0], 6, 2);
        push_atom(&mut graph, ids[1], 8, 0);
        push_atom(&mut graph, ids[2], 6, 2);
        excluded.extend(ids.into_iter().map(str::to_owned));
    }
    let ring = [
        "composite-phenylene-1",
        "composite-phenylene-2",
        "composite-phenylene-3",
        "composite-phenylene-4",
        "composite-phenylene-5",
        "composite-phenylene-6",
    ];
    for (index, id) in ring.iter().enumerate() {
        push_atom(
            &mut graph,
            id,
            6,
            if index == 0 || index == 3 { 0 } else { 1 },
        );
        excluded.push((*id).into());
    }
    add_path(
        &mut graph,
        &[&apices[0], left_arm[0], left_arm[1], left_arm[2], ring[0]],
    )?;
    add_path(
        &mut graph,
        &[
            ring[0], ring[1], ring[2], ring[3], ring[4], ring[5], ring[0],
        ],
    )?;
    add_path(
        &mut graph,
        &[
            ring[3],
            right_arm[2],
            right_arm[1],
            right_arm[0],
            &apices[1],
        ],
    )?;
    assign_kekule_matching_avoiding(&mut graph, &excluded, &forbidden)?;
    for [left, right] in [[ring[0], ring[1]], [ring[2], ring[3]], [ring[4], ring[5]]] {
        set_bond_kind(&mut graph, left, right, BondKind::Double)?;
    }
    for (index, id) in ring.iter().enumerate() {
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *id)
            .expect("P-27.6.2 composite phenylene atom remains in graph")
            .implicit_hydrogens = if index == 0 || index == 3 { 0 } else { 1 };
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn p276_three_core(graph: &ChemicalGraphV1) -> HashSet<usize> {
    let indices = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let adjacency = graph
        .atoms
        .iter()
        .map(|atom| {
            graph_neighbors(graph, &atom.id)
                .into_iter()
                .map(|neighbor| indices[neighbor.as_str()])
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut retained = (0..graph.atoms.len()).collect::<HashSet<_>>();
    loop {
        let removed = retained
            .iter()
            .copied()
            .filter(|index| {
                adjacency[*index]
                    .iter()
                    .filter(|neighbor| retained.contains(neighbor))
                    .count()
                    < 3
            })
            .collect::<Vec<_>>();
        if removed.is_empty() {
            return retained;
        }
        for index in removed {
            retained.remove(&index);
        }
    }
}

fn p276_bond_kind(graph: &ChemicalGraphV1, left: &str, right: &str) -> Option<BondKind> {
    graph
        .bonds
        .iter()
        .find(|bond| bond.atoms.contains(&left.into()) && bond.atoms.contains(&right.into()))
        .map(|bond| bond.kind)
}

fn name_generic_p276_composite_dicyclopropa_bridge(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    // P-27.6.2, PDF p. 287: recognize the whole composite bridge first, then
    // remove it and compare every symmetry-equivalent numbering of the
    // retained fullerene. Exact reconstruction preserves both fusion bonds'
    // required single-bond state and the para-phenylene Kekule pattern.
    let core = p276_three_core(graph);
    let parent_atoms = core.len();
    let (parent_bonds, parent_suffix) = match parent_atoms {
        60 => (C60_BONDS, "(C60-Ih)[5,6]fullerene"),
        70 => (C70_BONDS, "(C70-D5h(6))[5,6]fullerene"),
        _ => {
            return Err(unsupported_modified(
                "P-27.6.2 composite bridge does not leave a C60 or C70 three-core",
            ));
        }
    };
    let added = (0..graph.atoms.len())
        .filter(|index| !core.contains(index))
        .collect::<HashSet<_>>();
    if added.len() != 14 {
        return Err(unsupported_modified(
            "P-27.6.2 composite bridge requires fourteen noncage atoms",
        ));
    }
    let indices = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let added_neighbors = |index: usize| {
        graph_neighbors(graph, &graph.atoms[index].id)
            .into_iter()
            .map(|id| indices[id.as_str()])
            .filter(|neighbor| added.contains(neighbor))
            .collect::<Vec<_>>()
    };
    let core_neighbors = |index: usize| {
        graph_neighbors(graph, &graph.atoms[index].id)
            .into_iter()
            .map(|id| indices[id.as_str()])
            .filter(|neighbor| core.contains(neighbor))
            .collect::<Vec<_>>()
    };
    let apices = added
        .iter()
        .copied()
        .filter(|index| {
            let atom = &graph.atoms[*index];
            atom.atomic_number == 6
                && atom.implicit_hydrogens == 1
                && added_neighbors(*index).len() == 1
                && core_neighbors(*index).len() == 2
        })
        .collect::<Vec<_>>();
    if apices.len() != 2 {
        return Err(unsupported_modified(
            "P-27.6.2 composite bridge does not contain two cyclopropa apices",
        ));
    }

    let expected_arm = [(6, 2), (8, 0), (6, 2)];
    let mut arms = Vec::new();
    let mut anchors = Vec::new();
    for apex in &apices {
        let mut previous = *apex;
        let mut current = added_neighbors(*apex)[0];
        let mut arm = Vec::new();
        for expected in expected_arm {
            let atom = &graph.atoms[current];
            if (atom.atomic_number, atom.implicit_hydrogens) != expected
                || core_neighbors(current).len() != 0
                || p276_bond_kind(graph, &graph.atoms[previous].id, &graph.atoms[current].id)
                    != Some(BondKind::Single)
            {
                return Err(unsupported_modified(
                    "P-27.6.2 composite bridge arm does not match methano-oxy-methano",
                ));
            }
            arm.push(current);
            let next = added_neighbors(current)
                .into_iter()
                .filter(|neighbor| *neighbor != previous)
                .collect::<Vec<_>>();
            if next.len() != 1 {
                return Err(unsupported_modified(
                    "P-27.6.2 composite bridge arm is branched or incomplete",
                ));
            }
            previous = current;
            current = next[0];
        }
        arms.extend(arm);
        anchors.push(current);
    }
    if anchors[0] == anchors[1] {
        return Err(unsupported_modified(
            "P-27.6.2 composite bridge arms meet different para ring atoms",
        ));
    }

    let consumed = apices.iter().chain(&arms).copied().collect::<HashSet<_>>();
    let ring = added.difference(&consumed).copied().collect::<HashSet<_>>();
    if ring.len() != 6 || anchors.iter().any(|anchor| !ring.contains(anchor)) {
        return Err(unsupported_modified(
            "P-27.6.2 composite bridge center is not a six-membered ring",
        ));
    }
    for index in &ring {
        let atom = &graph.atoms[*index];
        let ring_neighbors = added_neighbors(*index)
            .into_iter()
            .filter(|neighbor| ring.contains(neighbor))
            .collect::<Vec<_>>();
        let expected_h = if anchors.contains(index) { 0 } else { 1 };
        if atom.atomic_number != 6
            || atom.implicit_hydrogens != expected_h
            || ring_neighbors.len() != 2
            || core_neighbors(*index).len() != 0
        {
            return Err(unsupported_modified(format!(
                "P-27.6.2 composite bridge atom {} is not 1,4-phenylene: Z={}, H={}, ring-degree={}, core-degree={}, anchor={}",
                atom.id,
                atom.atomic_number,
                atom.implicit_hydrogens,
                ring_neighbors.len(),
                core_neighbors(*index).len(),
                anchors.contains(index)
            )));
        }
    }
    let ring_bonds = graph
        .bonds
        .iter()
        .filter(|bond| {
            ring.contains(&indices[bond.atoms[0].as_str()])
                && ring.contains(&indices[bond.atoms[1].as_str()])
        })
        .collect::<Vec<_>>();
    if ring_bonds.len() != 6
        || ring_bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Double)
            .count()
            != 3
        || ring_bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Single)
            .count()
            != 3
        || ring.iter().any(|index| {
            ring_bonds
                .iter()
                .filter(|bond| {
                    bond.kind == BondKind::Double && bond.atoms.contains(&graph.atoms[*index].id)
                })
                .count()
                != 1
        })
    {
        return Err(unsupported_modified(
            "P-27.6.2 composite bridge phenylene bonds are not alternating",
        ));
    }
    let mut distance = HashMap::from([(anchors[0], 0usize)]);
    let mut queue = std::collections::VecDeque::from([anchors[0]]);
    while let Some(index) = queue.pop_front() {
        for neighbor in added_neighbors(index)
            .into_iter()
            .filter(|neighbor| ring.contains(neighbor))
        {
            if !distance.contains_key(&neighbor) {
                distance.insert(neighbor, distance[&index] + 1);
                queue.push_back(neighbor);
            }
        }
    }
    if distance.get(&anchors[1]) != Some(&3) {
        return Err(unsupported_modified(
            "P-27.6.2 composite bridge phenylene attachments are not para",
        ));
    }

    let mut recovered = graph.clone();
    let removed = added
        .iter()
        .map(|index| graph.atoms[*index].id.as_str())
        .collect::<Vec<_>>();
    remove_atoms(&mut recovered, &removed)?;
    let base = fullerene_graph(parent_atoms, parent_bonds, false)?;
    let recovered_indices = recovered
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let actual_pairs = apices
        .iter()
        .map(|apex| {
            core_neighbors(*apex)
                .into_iter()
                .map(|endpoint| recovered_indices[graph.atoms[endpoint].id.as_str()])
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut candidates = Vec::new();
    for mapping in fullerene_parent_assignments(parent_atoms, &base, &recovered)? {
        let mut pairs = actual_pairs
            .iter()
            .map(|endpoints| {
                let mut pair = endpoints
                    .iter()
                    .map(|endpoint| {
                        mapping
                            .iter()
                            .position(|actual| actual == endpoint)
                            .expect("fullerene assignment contains composite bridge endpoint")
                            + 1
                    })
                    .collect::<Vec<_>>();
                pair.sort_unstable();
                [pair[0], pair[1]]
            })
            .collect::<Vec<_>>();
        pairs.sort();
        let candidate = p276_composite_dicyclopropa_bridge_graph(
            parent_atoms,
            parent_bonds,
            [pairs[0], pairs[1]],
        )?;
        if fullerene_graphs_exact_match(&candidate, graph)? {
            candidates.push([pairs[0], pairs[1]]);
        }
    }
    candidates.sort();
    candidates.dedup();
    let pairs = candidates.into_iter().next().ok_or_else(|| {
        unsupported_modified("P-27.6.2 composite bridge parent numbering was not recoverable")
    })?;
    Ok(format!(
        "{P276_COMPOSITE_BRIDGE_PREFIX}{},{}:{},{}]{parent_suffix}",
        pairs[0][0], pairs[0][1], pairs[1][0], pairs[1][1]
    ))
}

fn push_atom(graph: &mut ChemicalGraphV1, id: &str, atomic_number: u8, hydrogens: u8) {
    graph.atoms.push(AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: hydrogens,
    });
}

fn add_path(graph: &mut ChemicalGraphV1, atoms: &[&str]) -> Result<(), NamingFailure> {
    for pair in atoms.windows(2) {
        add_single_bond(graph, pair[0], pair[1])?;
    }
    Ok(())
}

fn set_bond_kind(
    graph: &mut ChemicalGraphV1,
    left: &str,
    right: &str,
    kind: BondKind,
) -> Result<(), NamingFailure> {
    let bond = graph
        .bonds
        .iter_mut()
        .find(|bond| bond.atoms.contains(&left.into()) && bond.atoms.contains(&right.into()))
        .ok_or_else(|| {
            invalid(format!(
                "P-27 operation references absent bond {left}-{right}"
            ))
        })?;
    bond.kind = kind;
    Ok(())
}

fn remove_bond(graph: &mut ChemicalGraphV1, left: &str, right: &str) -> Result<(), NamingFailure> {
    let before = graph.bonds.len();
    graph.bonds.retain(|bond| {
        !((bond.atoms[0] == left && bond.atoms[1] == right)
            || (bond.atoms[0] == right && bond.atoms[1] == left))
    });
    if graph.bonds.len() == before {
        return Err(invalid(format!(
            "P-27 operation references absent bond {left}-{right}"
        )));
    }
    Ok(())
}

fn remove_atoms(graph: &mut ChemicalGraphV1, atoms: &[&str]) -> Result<(), NamingFailure> {
    for atom in atoms {
        if !graph.atoms.iter().any(|candidate| candidate.id == *atom) {
            return Err(invalid(format!(
                "P-27 operation references absent atom {atom}"
            )));
        }
    }
    graph
        .atoms
        .retain(|candidate| !atoms.contains(&candidate.id.as_str()));
    graph.bonds.retain(|bond| {
        !atoms.contains(&bond.atoms[0].as_str()) && !atoms.contains(&bond.atoms[1].as_str())
    });
    Ok(())
}

fn graph_neighbors(graph: &ChemicalGraphV1, atom_id: &str) -> Vec<String> {
    graph
        .bonds
        .iter()
        .filter_map(|bond| {
            if bond.atoms[0] == atom_id {
                Some(bond.atoms[1].clone())
            } else if bond.atoms[1] == atom_id {
                Some(bond.atoms[0].clone())
            } else {
                None
            }
        })
        .collect()
}

fn add_single_bond(
    graph: &mut ChemicalGraphV1,
    left: &str,
    right: &str,
) -> Result<(), NamingFailure> {
    if graph.bonds.iter().any(|bond| {
        (bond.atoms[0] == left && bond.atoms[1] == right)
            || (bond.atoms[0] == right && bond.atoms[1] == left)
    }) {
        return Err(invalid(format!(
            "P-27 operation duplicates bond {left}-{right}"
        )));
    }
    // P-27.4-P-27.6: several operations remove and then add multiple bonds;
    // bond identity must therefore be selected independently of vector length.
    let mut serial = graph.bonds.len() + 1;
    let id = loop {
        let candidate = format!("op-b{serial}");
        if graph.bonds.iter().all(|bond| bond.id != candidate) {
            break candidate;
        }
        serial += 1;
    };
    graph.bonds.push(BondV1 {
        id,
        atoms: [left.into(), right.into()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    Ok(())
}

fn assign_kekule_matching(
    graph: &mut ChemicalGraphV1,
    excluded: &[String],
) -> Result<(), NamingFailure> {
    assign_kekule_matching_avoiding(graph, excluded, &[])
}

fn assign_kekule_with_required_saturated_atoms(
    graph: &mut ChemicalGraphV1,
    required: &[String],
) -> Result<(), NamingFailure> {
    // P-27.4.1-.2/P-27.4.5: homo methylenes are necessarily saturated.
    // If nor leaves an odd number of remaining cage atoms, one additional
    // cage atom must be saturated before the rest can receive a Kekule
    // perfect matching. Try every such site; naming later chooses locants.
    let eligible_count = graph.atoms.len().saturating_sub(required.len());
    let optional = if eligible_count % 2 == 0 {
        vec![None]
    } else {
        graph
            .atoms
            .iter()
            .filter(|atom| !required.contains(&atom.id))
            .map(|atom| Some(atom.id.clone()))
            .collect::<Vec<_>>()
    };
    for extra in optional {
        let mut excluded = required.to_vec();
        if let Some(extra) = extra {
            excluded.push(extra);
        }
        let mut candidate = graph.clone();
        if assign_kekule_matching(&mut candidate, &excluded).is_err() {
            continue;
        }
        for id in &excluded {
            let bond_order_sum = candidate
                .bonds
                .iter()
                .filter(|bond| bond.atoms.contains(id))
                .map(|bond| match bond.kind {
                    BondKind::Single => 1usize,
                    BondKind::Double => 2,
                    _ => 0,
                })
                .sum::<usize>();
            if let Some(atom) = candidate.atoms.iter_mut().find(|atom| atom.id == *id) {
                atom.implicit_hydrogens = (4usize.saturating_sub(bond_order_sum)) as u8;
            }
        }
        candidate.validate().map_err(invalid)?;
        *graph = candidate;
        return Ok(());
    }
    Err(invalid(
        "P-27.4.5 homo/nor graph has no valence-complete Kekule form".into(),
    ))
}

fn assign_kekule_matching_avoiding(
    graph: &mut ChemicalGraphV1,
    excluded: &[String],
    forbidden: &[[String; 2]],
) -> Result<(), NamingFailure> {
    // P-27.4.2-.5/P-27.5.1 require double-bond rearrangement after topology
    // changes. A Kekule form is a perfect matching of the remaining sp2 cage
    // atoms. Excluded atoms are explicitly saturated or tricoordinate.
    for bond in &mut graph.bonds {
        bond.kind = BondKind::Single;
    }
    let eligible = graph
        .atoms
        .iter()
        .filter(|atom| !excluded.contains(&atom.id))
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    let mut matched = std::collections::HashSet::new();
    let mut matching = Vec::new();
    fn search(
        graph: &ChemicalGraphV1,
        eligible: &[String],
        forbidden: &[[String; 2]],
        matched: &mut std::collections::HashSet<String>,
        matching: &mut Vec<usize>,
    ) -> bool {
        let Some(atom) = eligible
            .iter()
            .filter(|atom| !matched.contains(*atom))
            .min_by_key(|atom| {
                graph
                    .bonds
                    .iter()
                    .filter(|bond| {
                        bond.atoms.contains(*atom)
                            && !forbidden.iter().any(|pair| {
                                bond.atoms.contains(&pair[0]) && bond.atoms.contains(&pair[1])
                            })
                            && bond
                                .atoms
                                .iter()
                                .any(|other| other != *atom && !matched.contains(other))
                    })
                    .count()
            })
        else {
            return true;
        };
        for (index, bond) in graph.bonds.iter().enumerate() {
            if forbidden
                .iter()
                .any(|pair| bond.atoms.contains(&pair[0]) && bond.atoms.contains(&pair[1]))
            {
                continue;
            }
            let other = if bond.atoms[0] == *atom {
                &bond.atoms[1]
            } else if bond.atoms[1] == *atom {
                &bond.atoms[0]
            } else {
                continue;
            };
            if !eligible.contains(other) || matched.contains(other) {
                continue;
            }
            matched.insert(atom.clone());
            matched.insert(other.clone());
            matching.push(index);
            if search(graph, eligible, forbidden, matched, matching) {
                return true;
            }
            matching.pop();
            matched.remove(atom);
            matched.remove(other);
        }
        false
    }
    if !search(graph, &eligible, forbidden, &mut matched, &mut matching) {
        return Err(invalid(
            "P-27 modified cage has no valence-complete Kekule matching".into(),
        ));
    }
    for index in matching {
        graph.bonds[index].kind = BondKind::Double;
    }
    for atom in &mut graph.atoms {
        // P-27.5.1/P-14.1: a replacement atom can carry a nonstandard λ
        // bonding number whether or not it participates in the matching.
        // Its operation-specific caller sets the hydrogen count afterward;
        // applying the standard number here would reject λ4 aza/λ3 sila.
        if atom.atomic_number != 6 {
            continue;
        }
        let bond_order_sum = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom.id))
            .map(|bond| match bond.kind {
                BondKind::Single => Ok(1usize),
                BondKind::Double => Ok(2),
                _ => Err(invalid(
                    "P-27 modified fullerene Kekule form requires single/double bonds".into(),
                )),
            })
            .sum::<Result<usize, _>>()?;
        let element = element_from_atomic_number(atom.atomic_number).map_err(invalid)?;
        let target = standard_bonding_number(element) as usize;
        atom.implicit_hydrogens = target.checked_sub(bond_order_sum).ok_or_else(|| {
            invalid(format!(
                "P-27 modified fullerene atom {} exceeds its standard bonding number",
                atom.id
            ))
        })? as u8;
    }
    Ok(())
}

fn modified_decisions(name: &str) -> Vec<RuleDecision> {
    let section =
        if name.starts_with("spiro[") || name.starts_with("dispiro[") || name.contains("spiro[") {
            // P-27.6.3: generic homo-derived spiro systems remain classified as
            // spiro fullerenes after leaving the printed-example registry.
            "P-27.6.3"
        } else if name.contains("methanooxymethano") {
            // P-27.6.2, final example: the cyclopropa components are joined by
            // a named composite bridge, so the governing operation is bridging.
            "P-27.6.2"
        } else if name.contains("cyclopropa")
            || name.contains("cyclopenta[")
            || name.contains("oxireno")
            || name.contains("dioxolo")
        {
            // P-27.6.1: generic three-membered fusion names no longer need to be
            // members of the printed-example registry to retain their authority.
            "P-27.6.1"
        } else if name.contains("-[1,2]benzeno(")
            || name.contains("-etheno(")
            || name.contains("etheno-")
            || SIMPLE_CARBON_BRIDGES
                .iter()
                .any(|(term, _)| name.contains(&format!("-{term}(")))
        {
            // P-27.6.2: generic simple carbon bridges are source-classified
            // without relying on membership in the printed-example registry.
            "P-27.6.2"
        } else if name.contains("homo")
            && C60_REPLACEMENT_ELEMENTS
                .iter()
                .any(|element| name.contains(a_prefix(*element)))
        {
            "P-27.5.2"
        } else if name.contains("homo") {
            "P-27.4.1"
        } else if name.contains("seco") {
            "P-27.4.3"
        } else if name.contains("cyclo") {
            "P-27.4.5"
        } else if name.contains("nor") {
            "P-27.4.2"
        } else {
            "P-27.5.1"
        };
    let mut decisions = vec![
        RuleDecision {
            rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
            source_section: section.into(),
            summary: "applied the locanted fullerene structure operation to the IUPAC-numbered cage".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p-27.3".into(),
            source_section: "P-27.3".into(),
            summary: "interpreted every operation locant in the systematic fullerene numbering of Fig. 2.29".into(),
        },
    ];
    if name.contains("nor") || name.contains("seco") {
        // P-52.2.6.1-.4, PDF pp. 450-453: nor, seco, and seconor
        // fullerene spellings are PINs only after the executable retained-
        // atom and intact-five/six-ring thresholds have both been met.
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-52.2.6".into(),
            source_section: "P-52.2.6".into(),
            summary:
                "selected the modified-fullerene PIN after satisfying both retained-atom and intact-ring thresholds"
                    .into(),
        });
    }
    decisions
}

fn replacement_decisions(name: &str, all_hetero: bool) -> Vec<RuleDecision> {
    let mut decisions = modified_decisions(name);
    if all_hetero {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-27.5.1.all-hetero-preselected".into(),
            source_section: "P-27.5.1".into(),
            summary:
                "classified complete cage replacement as a preselected all-hetero parent under P-12.2"
                    .into(),
        });
    }
    decisions
}

fn fullerene_result(
    atoms: usize,
    point_group: &str,
    environment: Option<usize>,
    saturated: bool,
) -> Result<NamingResult, NamingFailure> {
    let name = FullereneParent {
        carbon_atoms: atoms,
        point_group: point_group.into(),
        point_group_environment: environment,
        ring_sizes: vec![5, 6],
        saturated,
    }
    .render()
    .map_err(invalid)?;
    let definition = if saturated { "P-27.1.2" } else { "P-27.1.1" };
    Ok(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: format!("en.iupac2013.{}", definition.to_ascii_lowercase()),
                source_section: definition.into(),
                summary: if saturated {
                    "recognized the fully saturated fullerane cage".into()
                } else {
                    "recognized the closed three-coordinate carbon fullerene cage".into()
                },
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-27.2.1-p-27.2.3".into(),
                source_section: "P-27.2.1/P-27.2.3".into(),
                summary:
                    "rendered carbon count, point group, ring sizes, and preferred fullerene suffix"
                        .into(),
            },
        ],
        warnings: Vec::new(),
    })
}

fn fullerene_graph(
    atom_count: usize,
    bonds: &[(usize, usize, u8)],
    saturated: bool,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: (1..=atom_count)
            .map(|locant| AtomV1 {
                id: format!("a{locant}"),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: u8::from(saturated),
            })
            .collect(),
        bonds: bonds
            .iter()
            .enumerate()
            .map(|(index, (left, right, order))| BondV1 {
                id: format!("b{}", index + 1),
                atoms: [format!("a{left}"), format!("a{right}")],
                kind: if saturated || *order == 1 {
                    BondKind::Single
                } else {
                    BondKind::Double
                },
                dative_direction: None,
            })
            .collect(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "cage".into(),
            atoms: (1..=atom_count)
                .map(|locant| format!("a{locant}"))
                .collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn invalid(message: String) -> NamingFailure {
    NamingFailure::InvalidInput { message }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn p27_homo_operation_is_not_limited_to_the_printed_c60_bond() {
        // P-27.4.1: the 1-2 cage bond is a different edge class from the
        // printed 1-9 example. It exercises generic compound-locant parsing,
        // graph insertion, cage recovery, and preferred symmetry numbering.
        let name = "1(2)aH-1(2)a-homo(C60-Ih)[5,6]fullerene";
        let parsed = parse_generic_c60_homo(name).unwrap();
        assert_eq!(name_generic_c60_homo(&parsed.graph).unwrap(), name);
    }

    #[test]
    fn p27_homo_operation_uses_the_numbered_c70_topology() {
        // P-27.4.1 applies to numbered fullerene parents generally. C70 has
        // two reviewer-selected edge classes from the existing Fig. 2.29
        // topology; neither is a registered source-name fixture.
        for name in [
            "1(2)aH-1(2)a-homo(C70-D5h(6))[5,6]fullerene",
            "1(6)aH-1(6)a-homo(C70-D5h(6))[5,6]fullerene",
        ] {
            let parsed = parse_generic_c70_homo(name).unwrap();
            assert_eq!(name_generic_c70_homo(&parsed.graph).unwrap(), name);
            let mut reordered = parsed.graph;
            reordered.atoms.reverse();
            reordered.bonds.reverse();
            reordered.components[0].atoms.reverse();
            assert_eq!(name_generic_c70_homo(&reordered).unwrap(), name);
        }
    }

    #[test]
    fn p27_multiple_homo_operations_use_complete_compound_locants() {
        // P-27.4.1: multiplicative prefixes count every inserted methylene;
        // a second insertion into the same parent bond receives letter b.
        for name in [
            "1(9)aH,1(9)bH-1(9)a,1(9)b-dihomo(C60-Ih)[5,6]fullerene",
            "1(9)aH,2(12)aH-1(9)a,2(12)a-dihomo(C60-Ih)[5,6]fullerene",
        ] {
            let parsed = parse_generic_c60_homo(name).unwrap();
            assert_eq!(name_generic_c60_homo(&parsed.graph).unwrap(), name);
        }
    }

    #[test]
    fn p27_replacement_precedes_homo_after_homo_locant_selection() {
        // P-27.5.2: the printed aza example and an oxygen reviewer case use
        // one compositional path rather than registered-name fixtures.
        for name in [
            "1aH-1a-aza-1(9)a-homo(C60-Ih)[5,6]fullerene",
            "1a-oxa-1(9)a-homo(C60-Ih)[5,6]fullerene",
        ] {
            let parsed = parse_generic_c60_replaced_homo(name).unwrap();
            assert_eq!(name_generic_c60_replaced_homo(&parsed.graph).unwrap(), name);
        }
    }

    #[test]
    fn p27_c70_replacement_precedes_homo_after_parent_specific_locant_selection() {
        // P-27.5.2 is independent of cage size. The C70 route must use its
        // own numbered bond table when resolving the compound 1(9)a locant.
        for name in [
            "1aH-1a-aza-1(9)a-homo(C70-D5h(6))[5,6]fullerene",
            "1a-oxa-1(9)a-homo(C70-D5h(6))[5,6]fullerene",
        ] {
            let parsed = parse_generic_c70_replaced_homo(name).unwrap();
            assert_eq!(name_generic_c70_replaced_homo(&parsed.graph).unwrap(), name);
        }
    }

    #[test]
    fn p27_replacement_and_homo_are_compositional_on_cage_and_added_atoms() {
        // P-27.5.2: one homo atom may remain carbon, another may be replaced,
        // and a retained cage atom may be replaced in the same structure.
        // The homo locant set is selected first; replacement prefixes are
        // then cited before the nondetachable operation.
        let base = parse_generic_c60_homo("1(9)aH,1(9)bH-1(9)a,1(9)b-dihomo(C60-Ih)[5,6]fullerene")
            .unwrap();
        let mut graph = base.graph;
        let oxygen = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == "homo1_9_a")
            .unwrap();
        oxygen.atomic_number = 8;
        oxygen.implicit_hydrogens = 0;
        let silicon = graph.atoms.iter_mut().find(|atom| atom.id == "a2").unwrap();
        silicon.atomic_number = 14;
        silicon.implicit_hydrogens = 0;
        let name = name_generic_c60_replaced_homo(&graph).unwrap();
        let parsed = parse_generic_c60_replaced_homo(&name).unwrap();
        assert!(graph.is_isomorphic_to(&parsed.graph).unwrap(), "{name}");
        assert!(name.contains("-oxa-"), "{name}");
        assert!(name.contains("-sila-"), "{name}");
        assert!(name.contains("-dihomo("), "{name}");
    }

    #[test]
    fn p276_three_membered_fusions_are_generated_from_topology() {
        // P-27.6.1 printed homogeneous cyclopropa and oxireno sets.
        for name in [
            "3′H-cyclopropa[1,9](C60-Ih)[5,6]fullerene",
            "3′H-cyclopropa[1,2](C60-Ih)[5,6]fullerene",
            "oxireno[2′,3′:1,9](C60-Ih)[5,6]fullerene",
            "bis(oxireno)[2′,3′:1,9;2″,3″:2,12](C60-Ih)[5,6]fullerene",
            "tris(oxireno)[2′,3′:1,9;2″,3″:2,12;2‴,3‴:7,8](C60-Ih)[5,6]fullerene",
        ] {
            let parsed = parse_generic_p276_three_member_fusion(name).unwrap();
            assert_eq!(
                name_generic_p276_three_member_fusion(&parsed.graph).unwrap(),
                name
            );
        }
        assert_eq!(prime_marks(5), "′′′ ′′");
    }

    #[test]
    fn p276_benzeno_bridges_are_generated_from_topology() {
        for name in [
            "1,4-[1,2]benzeno(C70-D5h(6))[5,6]fullerene",
            "1,3-[1,2]benzeno(C60-Ih)[5,6]fullerene",
        ] {
            let parsed = parse_generic_p276_benzeno_bridge(name)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            assert_eq!(
                name_generic_p276_benzeno_bridge(&parsed.graph)
                    .unwrap_or_else(|error| panic!("{name}: {error:?}")),
                name
            );
        }
    }

    #[test]
    fn p276_saturated_heteromonocycle_spiro_uses_p24_component_numbering() {
        let name = "spiro[1,3-dioxolane-2,1′a-[1(9)a]homo(C60-Ih)[5,6]fullerene]";
        let parsed =
            parse_generic_p276_homo_spiro(name).unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(
            name_generic_p276_homo_spiro(&parsed.graph)
                .unwrap_or_else(|error| panic!("{name}: {error:?}")),
            name
        );
    }

    #[test]
    fn p276_simple_carbon_bridges_are_generated_from_topology() {
        // P-27.6.2 printed ethano bridge plus an unprinted C60 methano
        // bridge; the latter must not be mistaken for adjacent fusion.
        for name in [
            "1,4-ethano(C70-D5h(6))[5,6]fullerene",
            "1,3-methano(C60-Ih)[5,6]fullerene",
            // P-27.6.2/P-25.4 reviewer-created unsaturated bridge.
            "1,3-etheno(C60-Ih)[5,6]fullerene",
        ] {
            let parsed = parse_generic_p276_simple_bridge(name)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            assert_eq!(
                name_generic_p276_simple_bridge(&parsed.graph)
                    .unwrap_or_else(|error| panic!("{name}: {error:?}")),
                name
            );
        }
    }

    #[test]
    fn p276_homogeneous_heteroatom_bridges_reuse_the_p25_structure_table() {
        // P-27.6.2 delegates bridge prefixes to P-25.4.2.1.4. Exercise the
        // complete preselected homogeneous acyclic heteroatom table on one
        // nonadjacent C60 attachment pair.
        for term in [
            "epoxy",
            "epidioxy",
            "epitrioxy",
            "sulfano",
            "λ4-sulfano",
            "disulfano",
            "selano",
            "tellano",
            "silano",
            "stannano",
            "azano",
            "diazano",
            "diazeno",
            "epitriazano",
            "epitriaz[1]eno",
            "phosphano",
            "borano",
        ] {
            let name = format!("1,3-{term}(C60-Ih)[5,6]fullerene");
            let parsed = parse_generic_p276_simple_bridge(&name)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            assert_eq!(
                name_generic_p276_simple_bridge(&parsed.graph)
                    .unwrap_or_else(|error| panic!("{name}: {error:?}")),
                name
            );
        }
    }

    #[test]
    fn p276_homo_spiro_systems_are_generated_from_topology() {
        // P-27.6.3 printed cyclohexane example plus a reviewer-created
        // cyclopentane sharing the same homo-derived spiro atom.
        for name in [
            "spiro[cyclohexane-1,1′a-[1(9)a]homo(C60-Ih)[5,6]fullerene]",
            "spiro[cyclopentane-1,1′a-[1(9)a]homo(C60-Ih)[5,6]fullerene]",
            // P-27.6.3 applies the same homo-derived construction to the
            // independently numbered C70 parent.
            "spiro[cyclopentane-1,1′a-[1(9)a]homo(C70-D5h(6))[5,6]fullerene]",
        ] {
            let parsed = parse_generic_p276_homo_spiro(name).unwrap();
            assert_eq!(name_generic_p276_homo_spiro(&parsed.graph).unwrap(), name);
        }
    }

    #[test]
    fn p276_fused_cyclopropa_spiro_uses_the_organic_fusion_atom() {
        // P-27.6.3's second allowed origin is a fullerene already fused to an
        // organic ring. The cage atom is not the spiro center; fusion1 is.
        for name in [
            "spiro[cyclohexane-1,3″-cyclopropa[1,9](C60-Ih)[5,6]fullerene]",
            "spiro[cyclopropa[1,2](C70-D5h(6))[5,6]fullerene-3′,1″-cyclopropane]",
        ] {
            let parsed = parse_generic_p276_fused_cyclopropa_spiro(name)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            assert_eq!(
                name_generic_p276_fused_cyclopropa_spiro(&parsed.graph)
                    .unwrap_or_else(|error| panic!("{name}: {error:?}")),
                name
            );
        }
    }

    #[test]
    fn p276_fused_dicyclopropa_dispiro_recovers_both_organic_centers() {
        let source = "dispiro[cyclohexane-1,3″-dicyclopropa[1,9:52,60](C60-Ih)[5,6]fullerene-3‴,1⁗-cyclohexane]";
        let parsed = parse_generic_p276_fused_dicyclopropa_dispiro(source)
            .unwrap_or_else(|error| panic!("{source}: {error:?}"));
        assert_eq!(
            name_generic_p276_fused_dicyclopropa_dispiro(&parsed.graph).unwrap(),
            source
        );

        let reviewer =
            p276_fused_dicyclopropa_dispiro_graph(70, C70_BONDS, [[1, 2], [7, 8]], 5).unwrap();
        let reviewer_name = name_generic_p276_fused_dicyclopropa_dispiro(&reviewer).unwrap();
        assert!(reviewer_name.starts_with("dispiro[cyclopentane-"));
        assert!(reviewer_name.contains("(C70-D5h(6))[5,6]fullerene"));
        let reparsed = parse_generic_p276_fused_dicyclopropa_dispiro(&reviewer_name).unwrap();
        assert!(reparsed.graph.is_isomorphic_to(&reviewer).unwrap());
    }

    #[test]
    fn p276_fused_cyclobuta_mixed_dispiro_recovers_terminal_identity() {
        let source =
            "dispiro[cyclopropane-1,3″-cyclobuta[1,9](C60-Ih)[5,6]fullerene-4″,2‴-[1,3]dioxane]";
        let parsed = parse_generic_p276_fused_cyclobuta_mixed_dispiro(source)
            .unwrap_or_else(|error| panic!("{source}: {error:?}"));
        assert_eq!(
            name_generic_p276_fused_cyclobuta_mixed_dispiro(&parsed.graph).unwrap(),
            source
        );

        let reviewer = p276_fused_cyclobuta_mixed_dispiro_graph(70, C70_BONDS, [1, 2]).unwrap();
        let reviewer_name = name_generic_p276_fused_cyclobuta_mixed_dispiro(&reviewer).unwrap();
        assert!(reviewer_name.contains("(C70-D5h(6))[5,6]fullerene"));
        let reparsed = parse_generic_p276_fused_cyclobuta_mixed_dispiro(&reviewer_name).unwrap();
        assert!(reparsed.graph.is_isomorphic_to(&reviewer).unwrap());
    }

    #[test]
    fn p276_fused_fluorene_spiro_recovers_spiro_and_nitro_locants() {
        let source = "2″,7″-dinitrospiro[cyclopropa[1,9](C60-Ih)[5,6]fullerene-3′,9″-fluorene]";
        let parsed = parse_generic_p276_fused_fluorene_spiro(source)
            .unwrap_or_else(|error| panic!("{source}: {error:?}"));
        assert_eq!(
            name_generic_p276_fused_fluorene_spiro(&parsed.graph).unwrap(),
            source
        );

        let reviewer = p276_fused_fluorene_spiro_graph(70, C70_BONDS, [1, 2]).unwrap();
        let reviewer_name = name_generic_p276_fused_fluorene_spiro(&reviewer).unwrap();
        assert!(reviewer_name.contains("(C70-D5h(6))[5,6]fullerene"));
        let reparsed = parse_generic_p276_fused_fluorene_spiro(&reviewer_name).unwrap();
        assert!(reparsed.graph.is_isomorphic_to(&reviewer).unwrap());
    }

    #[test]
    fn p277_routes_other_cages_to_external_numbering_rules() {
        // P-27.7 contains a normative referral, not enough information to
        // invent a numbering for an otherwise syntactic C20 fullerene.
        let error = parse_p27_fullerene_parent("(C20-D3h)[5,6]fullerene").unwrap_err();
        assert!(matches!(
            error,
            NamingFailure::Unsupported { rule_area, .. }
                if rule_area == "P-27.7 other fullerene numbering classes"
        ));
    }

    #[test]
    fn p27_seco_operation_is_not_limited_to_the_printed_c60_bond() {
        // P-27.4.3: cleave the other C60 edge class and recover its lowest
        // systematic locant pair from the resulting open cage.
        let name = "1,2-seco(C60-Ih)[5,6]fullerene";
        let parsed = parse_generic_c60_seco(name).unwrap();
        assert_eq!(name_generic_c60_seco(&parsed.graph).unwrap(), name);
    }

    #[test]
    fn p27_multi_seco_recovers_every_cleaved_parent_bond() {
        // P-52.2.6.3, PDF p. 452: this printed C60 example proves the P-27.4.3
        // multiplicative grammar and the 11-ring PIN threshold with nine
        // colon-separated cleaved parent bonds.
        let name =
            "1,9:2,12:7,8:13,14:22,23:32,33:41,42:50,51:55,56-nonaseco(C60-Ih)[5,6]fullerene";
        let parsed = parse_generic_c60_seco(name).unwrap();
        assert_eq!(name_generic_c60_seco(&parsed.graph).unwrap(), name);
    }

    #[test]
    fn p27_c70_seco_recovers_single_and_multiple_cleaved_parent_bonds() {
        // P-27.4.3 is expressed for numbered fullerene parents generally, not
        // only for the printed C60 examples. These reviewer-created C70 cases
        // exercise both the single and multiplicative forms on the fixed
        // P-27.2.1 C70-D5h(6) numbering.
        for name in [
            "1,2-seco(C70-D5h(6))[5,6]fullerene",
            "1,2:3,4-diseco(C70-D5h(6))[5,6]fullerene",
        ] {
            let parsed = parse_generic_c70_seco(name).unwrap();
            assert_eq!(name_generic_c70_seco(&parsed.graph).unwrap(), name);
        }
    }

    #[test]
    fn p27_c70_seco_nor_composes_priority_and_citation_order() {
        // P-27.4.5: nor locants control assignment before seco pairs, while
        // the written name cites seco before nor. Construct from numbered C70
        // operations, regenerate the preferred form, then parse it back.
        let graph = seco_nor_parent_graph(70, C70_BONDS, &[[1, 2]], &[10]).unwrap();
        let name = name_generic_c70_seco_nor(&graph).unwrap();
        assert_eq!(name, "1,2-seco-10-nor(C70-D5h(6))[5,6]fullerene");
        let parsed = parse_generic_c70_seco_nor(&name).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
        assert_eq!(name_generic_c70_seco_nor(&parsed.graph).unwrap(), name);
    }

    #[test]
    fn p27_c70_homo_seco_composes_priority_and_citation_order() {
        // P-27.4.5: homo compound locants are assigned before seco pairs,
        // while citation reverses them. Both cited C70 bonds are real parent
        // edges and the reconstructed graph contains the inserted methylene.
        let name = "1(9)aH-2,12-seco-1(9)a-homo(C70-D5h(6))[5,6]fullerene";
        let parsed = parse_generic_c70_homo_seco(name).unwrap();
        assert_eq!(name_generic_c70_homo_seco(&parsed.graph).unwrap(), name);
    }

    #[test]
    fn p27_c70_homo_nor_composes_priority_and_citation_order() {
        // P-27.4.5: nor controls assignment before homo, while homo is cited
        // first. The C70 route must distinguish inserted methylene from
        // saturated carbons exposed by deletion through exact reconstruction.
        let name = "1(9)aH-1(9)a-homo-10-nor(C70-D5h(6))[5,6]fullerene";
        let parsed = parse_generic_c70_homo_nor(name).unwrap();
        assert_eq!(name_generic_c70_homo_nor(&parsed.graph).unwrap(), name);
    }

    #[test]
    fn p27_c70_homo_cyclo_uses_created_compound_locants() {
        // P-27.4.5's stated reason for homo-first assignment is that later
        // cyclo endpoints may be the newly created compound locants. This C70
        // graph uses two such endpoints and reconstructs both insertions.
        let name =
            "1(9)aH,2(12)aH-1(9)a,2(12)a-cyclo-1(9)a,2(12)a-dihomo(C70-D5h(6))[5,6]fullerene";
        let parsed = parse_generic_c70_homo_cyclo(name).unwrap();
        assert_eq!(name_generic_c70_homo_cyclo(&parsed.graph).unwrap(), name);
    }

    #[test]
    fn p27_c70_cyclo_nor_composes_priority_and_indicated_hydrogen() {
        // P-27.4.4-.5 reviewer-created C70 analogue: deleting atom 1 opens
        // neighbors 2 and 6 for a new bond; the saturated endpoint is cited
        // by indicated H, while nor controls locant assignment first.
        let name = "2H-2,6-cyclo-1-nor(C70-D5h(6))[5,6]fullerene";
        let parsed = parse_generic_c70_cyclo_nor(name).unwrap();
        assert_eq!(name_generic_c70_cyclo_nor(&parsed.graph).unwrap(), name);
    }

    #[test]
    fn p27_c70_dicyclo_nor_recovers_every_new_bond() {
        // P-27.4.4 explicitly requires multiplicative prefixes for two or
        // more newly formed bonds. Delete two separated C70 atoms, close one
        // pair of their surviving neighbors at each site, and recover both
        // ordered cyclo pairs from the attributed graph.
        let graph =
            cyclo_nor_parent_graph(70, C70_BONDS, &[2, 29], &[[2, 6], [29, 31]], &[1, 30]).unwrap();
        let name = name_generic_c70_cyclo_nor(&graph).unwrap();
        assert_eq!(
            name,
            "2H,29H-2,6:29,31-dicyclo-1,30-dinor(C70-D5h(6))[5,6]fullerene"
        );
        let parsed = parse_generic_c70_cyclo_nor(&name).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
        assert_eq!(name_generic_c70_cyclo_nor(&parsed.graph).unwrap(), name);
    }

    #[test]
    fn p27_c70_cyclo_seco_nor_uses_shared_three_operation_decomposition() {
        // P-27.4.5 reviewer-created three-operation graph. Nor is assigned
        // first, seco second, cyclo last; the rendered name reverses those
        // operation classes exactly as the source requires.
        let graph =
            cyclo_seco_nor_parent_graph(70, C70_BONDS, &[2], &[[2, 6]], &[[40, 41]], &[1]).unwrap();
        let name = name_generic_c70_cyclo_seco_nor(&graph).unwrap();
        assert_eq!(
            name,
            "2H-2,6-cyclo-40,41-seco-1-nor(C70-D5h(6))[5,6]fullerene"
        );
        let parsed = parse_generic_c70_cyclo_seco_nor(&name).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
        assert_eq!(
            name_generic_c70_cyclo_seco_nor(&parsed.graph).unwrap(),
            name
        );
    }

    #[test]
    fn p27_c60_four_structure_operations_share_one_inverse_decomposition() {
        // P-27.4.5 reviewer-created four-operation graph. The inserted
        // methylene supplies a compound cyclo locant; nor, homo, seco, and
        // cyclo are nevertheless compared in the source's assignment order.
        let graph = homo_cyclo_seco_nor_parent_graph(
            60,
            C60_BONDS,
            "(C60-Ih)[5,6]fullerene",
            "C60",
            &["homo1_9_a".into()],
            &[["homo1_9_a".into(), "a12".into()]],
            &[[40, 41]],
            &[(1, 9, 0)],
            &[10],
        )
        .unwrap();
        let name = name_generic_c60_homo_cyclo_seco_nor(&graph).unwrap();
        assert_eq!(
            name,
            "1(9)aH-1(9)a,12-cyclo-40,41-seco-1(9)a-homo-10-nor(C60-Ih)[5,6]fullerene"
        );
        let parsed = parse_generic_c60_homo_cyclo_seco_nor(&name).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
        assert_eq!(
            name_generic_c60_homo_cyclo_seco_nor(&parsed.graph).unwrap(),
            name
        );
    }

    #[test]
    fn p27_repeated_etheno_nor_is_decomposed_from_the_source_graph() {
        let name = "7,20:8,10:11,13:14,16:17,19-pentaetheno-1,2,3,4,5,6,9,12,15,18-decanor(C60-Ih)[5,6]fullerene";
        let parsed = parse_generic_p276_repeated_etheno_nor(name)
            .unwrap_or_else(|error| panic!("{error:?}"));
        assert_eq!(
            name_generic_p276_repeated_etheno_nor(&parsed.graph).unwrap(),
            name
        );
    }

    #[test]
    fn p27_cyclopenta_nor_is_decomposed_from_the_fused_component() {
        let source = "3′H-cyclopenta[7,8]-1,2,3,4,5,6,9,12,15,18-decanor(C60-Ih)[5,6]fullerene";
        let parsed = parse_generic_p276_cyclopenta_nor(source).unwrap();
        assert_eq!(
            name_generic_p276_cyclopenta_nor(&parsed.graph).unwrap(),
            source
        );

        let graph = p276_cyclopenta_nor_graph(70, C70_BONDS, [7, 8], &[1, 2, 3, 4, 5, 6]).unwrap();
        let name = name_generic_p276_cyclopenta_nor(&graph).unwrap();
        assert!(name.contains("cyclopenta["));
        assert!(name.ends_with("hexanor(C70-D5h(6))[5,6]fullerene"));
        let parsed = parse_generic_p276_cyclopenta_nor(&name).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
    }

    #[test]
    fn p27_c70_tricyclopropa_recovers_source_numbering_without_ids() {
        let source = "3′H,3″H,3‴H-tricyclopropa[7,22:33,34:46,47](C70-D5h(6))[5,6]fullerene";
        let parsed = parse_generic_p276_three_member_fusion(source).unwrap();
        assert_eq!(
            name_generic_p276_three_member_fusion(&parsed.graph).unwrap(),
            source
        );
        let mut without_frame = parsed.graph;
        let renames = without_frame
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (atom.id.clone(), format!("x{}", index + 1)))
            .collect::<HashMap<_, _>>();
        for (index, atom) in without_frame.atoms.iter_mut().enumerate() {
            atom.id = format!("x{}", index + 1);
        }
        for bond in &mut without_frame.bonds {
            for endpoint in &mut bond.atoms {
                *endpoint = renames[endpoint].clone();
            }
        }
        for component in &mut without_frame.components {
            for atom in &mut component.atoms {
                *atom = renames[atom].clone();
            }
        }
        let canonical = name_generic_p276_three_member_fusion(&without_frame).unwrap();
        assert_eq!(canonical, source);
        let reparsed = parse_generic_p276_three_member_fusion(&canonical).unwrap();
        assert!(reparsed.graph.is_isomorphic_to(&without_frame).unwrap());
    }

    #[test]
    fn p27_composite_dicyclopropa_bridge_is_decomposed_from_its_graph() {
        let source = "3′H,3″H-3′,3″-(methanooxymethano[1,4]benzenomethanooxymethano)dicyclopropa-[1,9:32,33](C60-Ih)[5,6]fullerene";
        let parsed = parse_generic_p276_composite_dicyclopropa_bridge(source).unwrap();
        assert_eq!(
            name_generic_p276_composite_dicyclopropa_bridge(&parsed.graph).unwrap(),
            source
        );
        let mut reordered = parsed.graph;
        let renames = reordered
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (atom.id.clone(), format!("composite-{index}")))
            .collect::<HashMap<_, _>>();
        for atom in &mut reordered.atoms {
            atom.id = renames[&atom.id].clone();
        }
        for bond in &mut reordered.bonds {
            for endpoint in &mut bond.atoms {
                *endpoint = renames[endpoint].clone();
            }
        }
        for component in &mut reordered.components {
            for member in &mut component.atoms {
                *member = renames[member].clone();
            }
        }
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        assert_eq!(
            name_generic_p276_composite_dicyclopropa_bridge(&reordered).unwrap(),
            source
        );

        let reviewer =
            p276_composite_dicyclopropa_bridge_graph(70, C70_BONDS, [[1, 2], [7, 8]]).unwrap();
        let reviewer_name = name_generic_p276_composite_dicyclopropa_bridge(&reviewer).unwrap();
        assert!(reviewer_name.ends_with("(C70-D5h(6))[5,6]fullerene"));
        let reparsed = parse_generic_p276_composite_dicyclopropa_bridge(&reviewer_name).unwrap();
        assert!(reparsed.graph.is_isomorphic_to(&reviewer).unwrap());
    }

    #[test]
    fn p27_repeated_etheno_nor_is_parent_parameterized_for_c70() {
        // P-27.6.2 is not a C60-only example table. This reviewer graph uses
        // the numbered C70 parent and independently reconstructs two ethene
        // bridges after two cage atoms are deleted.
        let graph =
            p276_repeated_etheno_nor_graph(70, C70_BONDS, &[[2, 5], [3, 6]], &[1, 9]).unwrap();
        let name = name_generic_p276_repeated_etheno_nor(&graph).unwrap();
        assert!(name.contains("-dietheno-"));
        assert!(name.contains("-dinor(C70-D5h(6))[5,6]fullerene"));
        let parsed = parse_generic_p276_repeated_etheno_nor(&name).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
    }

    #[test]
    fn p27_replacement_joins_the_complete_structure_operation_tuple() {
        // P-27.5.2, PDF pp. 283-284: skeletal replacement is cited before
        // cyclo/seco/homo/nor, but all four structure operations retain
        // their reverse locant-assignment priority. This is a real fifth
        // operation on the attributed graph, not a registered spelling.
        let base = "1(9)aH-1(9)a,12-cyclo-40,41-seco-1(9)a-homo-10-nor(C60-Ih)[5,6]fullerene";
        let mut graph = parse_generic_c60_homo_cyclo_seco_nor(base).unwrap().graph;
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == "a2")
            .expect("retained locant 2 survives the operation tuple")
            .atomic_number = atomic_number(Element::Si);
        let name = name_generic_c60_replaced_homo_cyclo_seco_nor(&graph).unwrap();
        assert_eq!(
            name,
            "1(9)aH-2-sila-1(9)a,12-cyclo-40,41-seco-1(9)a-homo-10-nor(C60-Ih)[5,6]fullerene"
        );
        let parsed = parse_generic_c60_replaced_homo_cyclo_seco_nor(&name).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
        assert_eq!(
            name_generic_c60_replaced_homo_cyclo_seco_nor(&parsed.graph).unwrap(),
            name
        );
    }

    #[test]
    fn p27_dinor_recovers_adjacent_and_isolated_deleted_cage_atoms() {
        // P-27.4.2: the printed example deletes the 1-9 edge class. This
        // reviewer-created pair also covers isolated deletion, which the
        // prose contrasts with deletion of a contiguous block.
        for name in [
            "1,2-dinor(C60-Ih)[5,6]fullerene",
            "1,3-dinor(C60-Ih)[5,6]fullerene",
        ] {
            let parsed = parse_generic_c60_nor(name).unwrap();
            assert_eq!(name_generic_c60_nor(&parsed.graph).unwrap(), name);
        }
    }

    #[test]
    fn p27_c70_nor_recovers_single_and_multiple_deleted_cage_atoms() {
        // P-27.4.2 retains the selected parent's systematic numbering. These
        // reviewer-created C70 cases cover the bare and multiplied operation
        // through induced-subgraph recovery rather than a name fixture.
        for name in [
            "1-nor(C70-D5h(6))[5,6]fullerene",
            "1,2-dinor(C70-D5h(6))[5,6]fullerene",
        ] {
            let parsed = parse_generic_c70_nor(name).unwrap();
            assert_eq!(name_generic_c70_nor(&parsed.graph).unwrap(), name);
        }
    }

    #[test]
    fn p27_nor_supports_single_and_larger_deleted_locant_sets() {
        // P-27.4.2, PDF p. 281: no exact deletion-count ceiling is stated,
        // and both blocks and isolated atoms are contemplated. These cases
        // exercise the bare singular prefix and the ordinary `tri` prefix.
        for name in [
            "1-nor(C60-Ih)[5,6]fullerene",
            "1,2,3-trinor(C60-Ih)[5,6]fullerene",
            "1,2,4-trinor(C60-Ih)[5,6]fullerene",
        ] {
            let parsed = parse_generic_c60_nor(name).unwrap();
            assert_eq!(name_generic_c60_nor(&parsed.graph).unwrap(), name);
        }
    }

    #[test]
    fn p52_pin_threshold_counts_the_c60_parent_faces() {
        // P-52.2.6.1-.2, PDF p. 450: C60 has 32 five-/six-membered rings and
        // a modified-fullerene PIN needs at least 31 carbons and 11 rings.
        assert_eq!(c60_five_six_membered_rings().len(), 32);
        let one_nor = parse_generic_c60_nor("1-nor(C60-Ih)[5,6]fullerene").unwrap();
        assert!(
            fullerene_fragment_meets_pin_threshold(&one_nor.graph, FullerenePinBase::C60).unwrap()
        );

        let mut only_thirty = fullerene_graph(60, C60_BONDS, false).unwrap();
        let removed = (1..=30)
            .map(|locant| format!("a{locant}"))
            .collect::<Vec<_>>();
        remove_atoms(
            &mut only_thirty,
            &removed.iter().map(String::as_str).collect::<Vec<_>>(),
        )
        .unwrap();
        assert!(
            !fullerene_fragment_meets_pin_threshold(&only_thirty, FullerenePinBase::C60).unwrap()
        );
    }

    #[test]
    fn p52_pin_threshold_counts_the_c70_parent_faces_and_atom_boundary() {
        // P-52.2.6.1-.2, PDF p. 450: C70 has 37 five-/six-membered rings and
        // its modified-fullerene PIN boundary is 36 retained atoms/13 rings.
        assert_eq!(c70_five_six_membered_rings().len(), 37);
        let one_nor = parse_generic_c70_nor("1-nor(C70-D5h(6))[5,6]fullerene").unwrap();
        assert!(
            fullerene_fragment_meets_pin_threshold(&one_nor.graph, FullerenePinBase::C70).unwrap()
        );

        let mut only_thirty_five = fullerene_graph(70, C70_BONDS, false).unwrap();
        let removed = (1..=35)
            .map(|locant| format!("a{locant}"))
            .collect::<Vec<_>>();
        remove_atoms(
            &mut only_thirty_five,
            &removed.iter().map(String::as_str).collect::<Vec<_>>(),
        )
        .unwrap();
        assert!(
            !fullerene_fragment_meets_pin_threshold(&only_thirty_five, FullerenePinBase::C70)
                .unwrap()
        );
    }

    #[test]
    fn p52_c70_seco_route_rejects_a_fragment_below_thirteen_parent_rings() {
        // P-52.2.6.3, PDF p. 452: the threshold governs the executable seco
        // route, not merely the advisory Chapter 5 helper. Greedily cleave
        // numbered parent edges until only twelve complete C70 faces remain.
        let rings = c70_five_six_membered_rings();
        let mut intact = rings.iter().collect::<Vec<_>>();
        let mut removed = Vec::<(usize, usize)>::new();
        while intact.len() >= 13 {
            let (left, right, _) = C70_BONDS
                .iter()
                .copied()
                .filter(|(left, right, _)| {
                    !removed.contains(&(*left - 1, *right - 1))
                        && !removed.contains(&(*right - 1, *left - 1))
                })
                .max_by_key(|(left, right, _)| {
                    intact
                        .iter()
                        .filter(|ring| ring.contains(&(left - 1)) && ring.contains(&(right - 1)))
                        .count()
                })
                .unwrap();
            removed.push((left - 1, right - 1));
            intact.retain(|ring| !(ring.contains(&(left - 1)) && ring.contains(&(right - 1))));
        }
        assert!(intact.len() < 13);

        let mut graph = fullerene_graph(70, C70_BONDS, false).unwrap();
        for (left, right) in removed {
            remove_bond(
                &mut graph,
                &format!("a{}", left + 1),
                &format!("a{}", right + 1),
            )
            .unwrap();
        }
        assert!(name_generic_c70_seco(&graph).is_err());
    }

    #[test]
    fn p27_cyclo_nor_recovers_operation_priority_from_the_graph() {
        // P-27.4.4-.5, PDF pp. 282-283: the source PIN is no longer a
        // registered fixture. The inverse removes the added bond, recovers
        // the deleted atom under every cage symmetry, compares `nor` before
        // `cyclo`, and only then renders the reverse citation order.
        let name = "2H-2,9-cyclo-1-nor(C60-Ih)[5,6]fullerene";
        let parsed = parse_generic_c60_cyclo_nor(name).unwrap();
        assert_eq!(name_generic_c60_cyclo_nor(&parsed.graph).unwrap(), name);
        let other_edge_class = "2H-2,5-cyclo-1-nor(C60-Ih)[5,6]fullerene";
        let parsed = parse_generic_c60_cyclo_nor(other_edge_class).unwrap();
        assert_eq!(
            name_generic_c60_cyclo_nor(&parsed.graph).unwrap(),
            other_edge_class
        );
    }

    #[test]
    fn p27_seco_nor_uses_assignment_priority_and_reverse_citation_order() {
        // P-27.4.5, PDF pp. 282-283: this reviewer-generated mixed operation
        // is not a source registry member. Graph naming must minimize the nor
        // set before the seco set, then cite seco before nor.
        let graph = seco_nor_parent_graph(60, C60_BONDS, &[[1, 2]], &[10]).unwrap();
        let name = name_generic_c60_seco_nor(&graph).unwrap();
        let seco = name.find("seco").unwrap();
        let nor = name.find("nor").unwrap();
        assert!(seco < nor, "{name}");
        let parsed = parse_generic_c60_seco_nor(&name).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
        assert_eq!(name_generic_c60_seco_nor(&parsed.graph).unwrap(), name);
    }

    #[test]
    fn p27_homo_nor_preserves_created_locants_for_later_operations() {
        // P-27.4.5, PDF p. 282: nor controls the first locant comparison,
        // homo is assigned next because its created locants may be needed by
        // later operations, and citation reverses the two prefixes.
        let mut graph = homo_nor_parent_graph(
            60,
            C60_BONDS,
            "(C60-Ih)[5,6]fullerene",
            "C60",
            &[(1, 9, 0)],
            &[10],
        )
        .unwrap();
        graph.atoms.reverse();
        graph.bonds.reverse();
        graph.components[0].atoms.reverse();
        let name = name_generic_c60_homo_nor(&graph).unwrap();
        assert!(
            name.find("homo").unwrap() < name.find("nor").unwrap(),
            "{name}"
        );
        let parsed = parse_generic_c60_homo_nor(&name).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
        assert_eq!(name_generic_c60_homo_nor(&parsed.graph).unwrap(), name);
    }

    #[test]
    fn p27_homo_seco_assigns_homo_before_reversing_citation_order() {
        // P-27.4.5, PDF pp. 282-283: homo compound locants are assigned
        // before seco pairs, although seco is cited before homo.
        let mut graph = homo_seco_parent_graph(
            60,
            C60_BONDS,
            "(C60-Ih)[5,6]fullerene",
            "C60",
            &[(1, 9, 0)],
            &[[2, 12]],
        )
        .unwrap();
        graph.atoms.reverse();
        graph.bonds.reverse();
        graph.components[0].atoms.reverse();
        let name = name_generic_c60_homo_seco(&graph).unwrap();
        assert!(
            name.find("seco").unwrap() < name.find("homo").unwrap(),
            "{name}"
        );
        let parsed = parse_generic_c60_homo_seco(&name).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
        assert_eq!(name_generic_c60_homo_seco(&parsed.graph).unwrap(), name);
    }

    #[test]
    fn p27_homo_cyclo_supports_created_compound_locants() {
        // P-27.4.5, PDF p. 282: homo is assigned before cyclo specifically
        // because a created compound locant may be needed by cyclo.
        let homo = [(1, 9, 0), (2, 12, 0)];
        let endpoints = ["homo1_9_a".to_owned(), "homo2_12_a".to_owned()];
        for endpoints in [endpoints] {
            let mut graph = homo_cyclo_parent_graph(
                60,
                C60_BONDS,
                "(C60-Ih)[5,6]fullerene",
                "C60",
                &homo,
                endpoints,
            )
            .unwrap();
            graph.atoms.reverse();
            graph.bonds.reverse();
            graph.components[0].atoms.reverse();
            let name = name_generic_c60_homo_cyclo(&graph).unwrap();
            assert!(
                name.find("cyclo").unwrap() < name.find("homo").unwrap(),
                "{name}"
            );
            let parsed = parse_generic_c60_homo_cyclo(&name).unwrap();
            assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
            assert_eq!(name_generic_c60_homo_cyclo(&parsed.graph).unwrap(), name);
        }
    }

    #[test]
    fn p27_replacement_nor_gives_structure_modification_lower_locants() {
        // P-27.5.2, PDF p. 283: nor controls the first locant comparison,
        // but the replacement prefix is cited before nor.
        let mut graph =
            replacement_nor_parent_graph(60, C60_BONDS, "C60", &[], &[(1, 3, Element::N)], &[10])
                .unwrap();
        graph.atoms.reverse();
        graph.bonds.reverse();
        graph.components[0].atoms.reverse();
        let name = name_generic_c60_replacement_nor(&graph).unwrap();
        assert!(
            name.find("aza").unwrap() < name.find("nor").unwrap(),
            "{name}"
        );
        let parsed = parse_generic_c60_replacement_nor(&name).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
        assert_eq!(
            name_generic_c60_replacement_nor(&parsed.graph).unwrap(),
            name
        );
    }

    #[test]
    fn p27_replacement_seco_gives_bond_cleavage_lower_locants() {
        // P-27.5.2, PDF p. 283: seco pair locants are compared before
        // replacement sites, although replacement is cited first.
        let mut graph = replacement_seco_parent_graph(
            60,
            C60_BONDS,
            "C60",
            &[],
            &[(1, 4, Element::Si)],
            &[[2, 12]],
        )
        .unwrap();
        graph.atoms.reverse();
        graph.bonds.reverse();
        graph.components[0].atoms.reverse();
        let name = name_generic_c60_replacement_seco(&graph).unwrap();
        assert!(
            name.find("sila").unwrap() < name.find("seco").unwrap(),
            "{name}"
        );
        let parsed = parse_generic_c60_replacement_seco(&name).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
        assert_eq!(
            name_generic_c60_replacement_seco(&parsed.graph).unwrap(),
            name
        );
    }

    #[test]
    fn p27_replacement_cyclo_gives_new_bond_lower_locants() {
        // P-27.4.4/P-27.5.2, PDF pp. 282-283: cyclo locants are compared
        // before replacement sites, although replacement is cited first.
        let mut graph = replacement_cyclo_parent_graph(
            60,
            C60_BONDS,
            "C60",
            &[],
            &[(1, 4, Element::Si)],
            [1, 3],
        )
        .unwrap();
        graph.atoms.reverse();
        graph.bonds.reverse();
        graph.components[0].atoms.reverse();
        let name = name_generic_c60_replacement_cyclo(&graph).unwrap();
        assert!(
            name.find("sila").unwrap() < name.find("cyclo").unwrap(),
            "{name}"
        );
        let parsed = parse_generic_c60_replacement_cyclo(&name).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
        assert_eq!(
            name_generic_c60_replacement_cyclo(&parsed.graph).unwrap(),
            name
        );
    }

    #[test]
    fn p27_replacement_fullerane_uses_saturated_parent_ending() {
        // P-27.5.1, PDF p. 283: when the cage cannot contain double bonds,
        // the replacement parent uses the fullerane ending.
        for replacements in [
            vec![(1, 4, Element::Si)],
            vec![(1, 3, Element::N), (2, 4, Element::Si)],
        ] {
            let mut graph =
                replacement_fullerane_parent_graph(60, C60_BONDS, &replacements).unwrap();
            graph.atoms.reverse();
            graph.bonds.reverse();
            graph.components[0].atoms.reverse();
            let name = name_generic_c60_replacement_fullerane(&graph).unwrap();
            assert!(name.ends_with("fullerane"), "{name}");
            let parsed = parse_generic_c60_replacement_fullerane(&name).unwrap();
            assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
            assert_eq!(
                name_generic_c60_replacement_fullerane(&parsed.graph).unwrap(),
                name
            );
        }
    }

    #[test]
    fn p27_c70_replacement_uses_c70_numbering_and_symmetry() {
        // P-27.5.1 applies skeletal replacement to the selected fullerene
        // parent. These reviewer-created C70 cases exercise singular and
        // grouped replacement through attributed graph recovery.
        for name in [
            "sila(C70-D5h(6))[5,6]fullerene",
            "1,2-disila(C70-D5h(6))[5,6]fullerene",
        ] {
            let parsed = parse_generic_c70_replacement(name).unwrap();
            assert_eq!(name_generic_c70_replacement(&parsed.graph).unwrap(), name);
        }
    }

    #[test]
    fn p27_c70_replacement_fullerane_uses_saturated_c70_parent() {
        // P-27.5.1 selects `fullerane` whenever the parent cannot retain
        // double bonds. The ending and graph saturation are parent-generic.
        for name in [
            "sila(C70-D5h(6))[5,6]fullerane",
            "1-aza-2-sila(C70-D5h(6))[5,6]fullerane",
        ] {
            let parsed = parse_generic_c70_replacement_fullerane(name).unwrap();
            assert_eq!(
                name_generic_c70_replacement_fullerane(&parsed.graph).unwrap(),
                name
            );
        }
    }

    #[test]
    fn p27_c70_replacement_seco_uses_reverse_assignment_priority() {
        // P-27.5.2: seco controls locant assignment before replacement, but
        // replacement is cited first. The rule is independent of cage size.
        let name = "sila-2,12-seco(C70-D5h(6))[5,6]fullerene";
        let parsed = parse_generic_c70_replacement_seco(name).unwrap();
        assert_eq!(
            name_generic_c70_replacement_seco(&parsed.graph).unwrap(),
            name
        );
    }

    #[test]
    fn p27_c70_replacement_nor_uses_reverse_assignment_priority() {
        // P-27.5.2: nor controls locant assignment before replacement, while
        // the replacement prefix is cited first on the selected C70 parent.
        let name = "aza-10-nor(C70-D5h(6))[5,6]fullerene";
        let parsed = parse_generic_c70_replacement_nor(name).unwrap();
        assert_eq!(
            name_generic_c70_replacement_nor(&parsed.graph).unwrap(),
            name
        );
    }

    #[test]
    fn p27_c70_replacement_cyclo_uses_reverse_assignment_priority() {
        // P-27.5.2: cyclo controls locants before replacement, whereas the
        // replacement prefix remains first in citation order on C70.
        let name = "sila-1,3-cyclo(C70-D5h(6))[5,6]fullerene";
        let parsed = parse_generic_c70_replacement_cyclo(name).unwrap();
        assert_eq!(
            name_generic_c70_replacement_cyclo(&parsed.graph).unwrap(),
            name
        );
    }

    #[test]
    fn p27_skeletal_replacement_compares_complete_cage_locant_sets() {
        // P-27.5.1-.2: two silicon replacements are not a registered source
        // graph. Their preferred locants are recovered over C60 symmetry.
        for name in [
            "sila(C60-Ih)[5,6]fullerene",
            "2H-1-aza(C60-Ih)[5,6]fullerene",
            "1,2-disila(C60-Ih)[5,6]fullerene",
            "1λ4-aza(C60-Ih)[5,6]fullerene",
            "1λ5-phospha(C60-Ih)[5,6]fullerene",
            "2H-1λ3-fluora(C60-Ih)[5,6]fullerene",
            "2H-1λ3-sila(C60-Ih)[5,6]fullerene",
            "3H-1-aza-2-sila(C60-Ih)[5,6]fullerene",
        ] {
            let parsed = parse_generic_c60_replacement(name).unwrap();
            assert_eq!(name_generic_c60_replacement(&parsed.graph).unwrap(), name);
        }
    }

    #[test]
    fn p27_all_hetero_cages_omit_exhaustive_replacement_locants() {
        // P-27.5.1/P-12.2: complete same-element replacement is rendered
        // as one multiplied a-prefix and is a preselected all-hetero parent.
        let c60 = "hexacontaaza(C60-Ih)[5,6]fullerane";
        let parsed_c60 = parse_generic_c60_replacement_fullerane(c60).unwrap();
        assert_eq!(
            name_generic_c60_replacement_fullerane(&parsed_c60.graph).unwrap(),
            c60
        );
        let named_c60 = name_p27_modified_fullerene(&parsed_c60.graph).unwrap();
        assert_eq!(named_c60.name, c60);
        assert_eq!(named_c60.kind, NameKind::Systematic);
        assert!(named_c60.decisions.iter().any(|decision| {
            decision.rule_id == "en.iupac2013.p-27.5.1.all-hetero-preselected"
        }));

        let c70 = "heptacontasila(C70-D5h(6))[5,6]fullerene";
        let parsed_c70 = parse_generic_c70_replacement(c70).unwrap();
        assert_eq!(
            name_generic_c70_replacement(&parsed_c70.graph).unwrap(),
            c70
        );
        let named_c70 = name_p27_modified_fullerene(&parsed_c70.graph).unwrap();
        assert_eq!(named_c70.name, c70);
        assert_eq!(named_c70.kind, NameKind::Systematic);
        assert!(parsed_c70.decisions.iter().any(|decision| {
            decision.rule_id == "en.iupac2013.p-27.5.1.all-hetero-preselected"
        }));
    }

    #[test]
    fn p27_larger_monocyclic_fusions_are_component_derived() {
        // P-27.6.1, PDF pp. 284-286: the rule is not confined to the
        // printed three-membered and dioxolo components. Monocyclic
        // hydrocarbons omit their component locants, retain a single fusion
        // bond, and receive the maximum noncumulative double bonds.
        for (component_name, indicated_hydrogen, expected) in [
            ("cyclobutane", None, "cyclobuta[1,9](C60-Ih)[5,6]fullerene"),
            (
                "cyclopentane",
                Some(3),
                "3′H-cyclopenta[1,9](C60-Ih)[5,6]fullerene",
            ),
            ("benzene", None, "benzo[1,9](C60-Ih)[5,6]fullerene"),
        ] {
            let component = parse_hydrocarbon_name(component_name).unwrap().graph;
            let graph = p276_monocycle_fusion_graph(
                60,
                C60_BONDS,
                &component,
                (1, 2),
                (1, 9),
                indicated_hydrogen,
            )
            .unwrap();
            assert_eq!(
                name_generic_p276_monocycle_fusion(&graph).unwrap(),
                expected
            );
            let parsed = parse_generic_p276_monocycle_fusion(expected).unwrap();
            assert!(fullerene_graphs_exact_match(&graph, &parsed.graph).unwrap());
        }

        let pyridine = p25_component_graph("pyridine").unwrap();
        let pyrido = "pyrido[2′,3′:1,9](C60-Ih)[5,6]fullerene";
        let graph =
            p276_monocycle_fusion_graph(60, C60_BONDS, &pyridine, (2, 3), (1, 9), None).unwrap();
        assert_eq!(name_generic_p276_monocycle_fusion(&graph).unwrap(), pyrido);
        let parsed = parse_generic_p276_monocycle_fusion(pyrido).unwrap();
        assert!(fullerene_graphs_exact_match(&graph, &parsed.graph).unwrap());
    }
}
