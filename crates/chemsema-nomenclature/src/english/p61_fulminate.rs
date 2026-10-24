use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    GraphAssumptionV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6110FulminateParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

const FORMONITRILE_OXIDE: &str = "formonitrile oxide";
const N_HYDROXY_LAMBDA2_METHANAMINE: &str = "N-hydroxy-λ2-methanamine";

pub fn name_p61_10_fulminate(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty() {
        return Err(unsupported("multiple components or stereochemistry"));
    }
    for (name, target, summary) in [
        (
            FORMONITRILE_OXIDE,
            formonitrile_oxide_graph(),
            "selected formonitrile oxide and rejected ambiguous fulminate/isofulminate terminology",
        ),
        (
            N_HYDROXY_LAMBDA2_METHANAMINE,
            n_hydroxy_lambda2_methanamine_graph(),
            "selected the hydroxylamine-based preferred name for the HO-N=C isomer and rejected ambiguous fulminato terminology",
        ),
    ] {
        if graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(name, summary));
        }
    }
    Err(unsupported(
        "not a supported P-61.10 formonitrile-oxide or hydroxylamine-isomer example",
    ))
}

pub fn parse_p61_10_fulminate(name: &str) -> Result<P6110FulminateParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-61.10 name has surrounding whitespace or is empty",
        ));
    }
    let (graph, summary) = match name {
        FORMONITRILE_OXIDE => (
            formonitrile_oxide_graph(),
            "selected formonitrile oxide and rejected ambiguous fulminate/isofulminate terminology",
        ),
        N_HYDROXY_LAMBDA2_METHANAMINE => (
            n_hydroxy_lambda2_methanamine_graph(),
            "selected the hydroxylamine-based preferred name for the HO-N=C isomer and rejected ambiguous fulminato terminology",
        ),
        _ => {
            return Err(unsupported(
                "not a supported P-61.10 formonitrile-oxide or hydroxylamine-isomer example",
            ));
        }
    };
    let named = result(name, summary);
    Ok(P6110FulminateParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn formonitrile_oxide_graph() -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        // P-61.10 names HCNO as formonitrile oxide; the later, more
        // structure-specific P-66.5.4.1 nitrile-oxide rule supplies the
        // charge-separated C#[N+][O-] graph used by the shared public API.
        atoms: vec![
            atom("c1", 6, 1),
            charged_atom("n1", 7, 1, 0),
            charged_atom("o1", 8, -1, 0),
        ],
        bonds: vec![
            bond("b_c_n", "c1", "n1", BondKind::Triple),
            bond("b_n_o", "n1", "o1", BondKind::Single),
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: ["c1", "n1", "o1"].into_iter().map(String::from).collect(),
            count: 1,
        }],
        assumptions: Vec::<GraphAssumptionV1>::new(),
    }
}

fn n_hydroxy_lambda2_methanamine_graph() -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![atom("c1", 6, 2), atom("n1", 7, 0), atom("o1", 8, 1)],
        bonds: vec![
            bond("b_c_n", "c1", "n1", BondKind::Double),
            bond("b_n_o", "n1", "o1", BondKind::Single),
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: ["c1", "n1", "o1"].into_iter().map(String::from).collect(),
            count: 1,
        }],
        assumptions: Vec::<GraphAssumptionV1>::new(),
    }
}

fn atom(id: &str, atomic_number: u8, implicit_hydrogens: u8) -> AtomV1 {
    charged_atom(id, atomic_number, 0, implicit_hydrogens)
}

fn charged_atom(id: &str, atomic_number: u8, formal_charge: i16, implicit_hydrogens: u8) -> AtomV1 {
    AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge,
        radical: RadicalState::None,
        implicit_hydrogens,
    }
}

fn bond(id: &str, a: &str, b: &str, kind: BondKind) -> BondV1 {
    BondV1 {
        id: id.into(),
        atoms: [a.into(), b.into()],
        kind,
        dative_direction: None,
    }
}

fn result(name: &str, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p61.10.formonitrile-oxide".into(),
            source_section: "P-61.10".into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-61.10 first public fulminate replacement slice".into(),
    }
}
