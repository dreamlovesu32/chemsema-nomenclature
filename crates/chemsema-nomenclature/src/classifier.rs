use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};

use crate::graph::{BondKind, ChemicalGraphV1, RadicalState};

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct GraphClassificationV1 {
    pub schema: String,
    pub family: String,
    pub features: Vec<String>,
    pub elements: Vec<u8>,
    pub component_count: usize,
    pub atom_count: usize,
    pub bond_count: usize,
    pub cycle_rank: isize,
}

pub const GRAPH_CLASSIFICATION_V1_SCHEMA: &str = "chemsema-nomenclature/graph-classification/1";

pub fn classify_graph_v1(graph: &ChemicalGraphV1) -> GraphClassificationV1 {
    let elements = graph
        .atoms
        .iter()
        .map(|atom| atom.atomic_number)
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect::<Vec<_>>();
    let declared_components = graph.components.len().max(1);
    let cycle_rank =
        graph.bonds.len() as isize - graph.atoms.len() as isize + declared_components as isize;
    let has_aromatic = graph
        .bonds
        .iter()
        .any(|bond| bond.kind == BondKind::Aromatic);
    let has_dative = graph.bonds.iter().any(|bond| bond.kind == BondKind::Dative);
    let has_higher_order = graph
        .bonds
        .iter()
        .any(|bond| bond.kind == BondKind::Quadruple);
    let has_charge = graph.atoms.iter().any(|atom| atom.formal_charge != 0);
    let has_radical = graph
        .atoms
        .iter()
        .any(|atom| atom.radical != RadicalState::None);
    let has_isotope = graph.atoms.iter().any(|atom| atom.isotope.is_some());
    let has_stereo = !graph.stereo.is_empty();
    let has_carbon = elements.contains(&6);
    let has_nitrogen = elements.contains(&7);
    let has_oxygen = elements.contains(&8);
    let has_phosphorus = elements.contains(&15);
    let has_chalcogen = elements
        .iter()
        .any(|element| matches!(element, 16 | 34 | 52));
    let has_halogen = elements
        .iter()
        .any(|element| matches!(element, 9 | 17 | 35 | 53 | 85));
    let has_other_hetero = elements.iter().any(|element| {
        !matches!(
            element,
            1 | 6 | 7 | 8 | 9 | 15 | 16 | 17 | 34 | 35 | 52 | 53 | 85
        )
    });

    let mut features = Vec::new();
    if declared_components > 1 {
        features.push("multi-component".into());
    }
    if has_aromatic {
        features.push("aromatic".into());
    }
    if cycle_rank > 0 {
        features.push("cyclic".into());
    }
    if has_charge {
        features.push("charged".into());
    }
    if has_radical {
        features.push("radical".into());
    }
    if has_isotope {
        features.push("isotopic".into());
    }
    if has_stereo {
        features.push("stereochemical".into());
    }
    if has_dative {
        features.push("dative".into());
    }
    if has_higher_order {
        features.push("higher-order-bond".into());
    }
    if has_oxygen {
        features.push("oxygen".into());
    }
    if has_nitrogen {
        features.push("nitrogen".into());
    }
    if has_phosphorus {
        features.push("phosphorus".into());
    }
    if has_chalcogen {
        features.push("chalcogen".into());
    }
    if has_halogen {
        features.push("halogen".into());
    }
    if has_other_hetero {
        features.push("other-heteroatom".into());
    }

    let family = if declared_components > 1 {
        "multi-component"
    } else if has_charge {
        "charged-or-salt"
    } else if has_aromatic && has_oxygen {
        "aromatic-oxygen-functional"
    } else if has_aromatic && has_halogen {
        "aromatic-halogen"
    } else if has_aromatic && has_carbon && elements.iter().all(|element| *element == 6) {
        "aromatic-hydrocarbon"
    } else if has_phosphorus {
        "organophosphorus"
    } else if has_nitrogen {
        "nitrogen-functional"
    } else if has_oxygen && has_chalcogen {
        "oxygen-chalcogen-functional"
    } else if has_oxygen {
        "oxygen-functional"
    } else if has_chalcogen {
        "chalcogen-functional"
    } else if has_halogen && has_carbon {
        "halogenated-hydrocarbon"
    } else if has_carbon && elements.iter().all(|element| *element == 6) {
        "hydrocarbon"
    } else if has_halogen {
        "halogen-parent-or-ion"
    } else {
        "other"
    }
    .into();

    GraphClassificationV1 {
        schema: GRAPH_CLASSIFICATION_V1_SCHEMA.into(),
        family,
        features,
        elements,
        component_count: declared_components,
        atom_count: graph.atoms.len(),
        bond_count: graph.bonds.len(),
        cycle_rank,
    }
}
