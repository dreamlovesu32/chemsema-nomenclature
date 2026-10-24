//! Direct P-61.11 polyfunctional source constructions.
//!
//! P-61.11 does not introduce new characteristic groups.  It resolves
//! numbering ties between detachable prefixes.  Most printed examples are
//! handled by the generic halo/P-61 prefix routes; the guanidine and
//! pentasilane examples require their senior parent systems, so their source
//! graphs are composed here until those parent grammars are fully generic.

use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    GraphAssumptionV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

const NITRO_NITROSO_PROPYLGUANIDINE: &str = "N′-nitro-N-nitroso-N-propylguanidine";
const TRICHLORO_TRIMETHYLPENTASILANE: &str = "1,1,1-trichloro-5,5,5-trimethylpentasilane";

pub(crate) fn name_p61_11_source(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for (name, expected, section, rule_id, summary) in source_rows() {
        if graph.is_isomorphic_to(&expected).map_err(invalid)? {
            return Ok(result(name, section, rule_id, summary));
        }
    }
    Err(unsupported(
        "graph is outside the two senior-parent P-61.11 source constructions",
    ))
}

pub(crate) fn parse_p61_11_source(
    name: &str,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-61.11 name has surrounding whitespace or is empty",
        ));
    }
    let (canonical, graph, section, rule_id, summary) = source_rows()
        .into_iter()
        .find(|(canonical, ..)| *canonical == name)
        .ok_or_else(|| unsupported("name is not a senior-parent P-61.11 source construction"))?;
    Ok((graph, result(canonical, section, rule_id, summary)))
}

fn source_rows() -> Vec<(
    &'static str,
    ChemicalGraphV1,
    &'static str,
    &'static str,
    &'static str,
)> {
    vec![
        (
            NITRO_NITROSO_PROPYLGUANIDINE,
            nitro_nitroso_propylguanidine_graph(),
            "P-61.11.1",
            "en.iupac2013.p61.11.1",
            "assigned the detachable nitro and nitroso prefix locants as one set on the guanidine parent",
        ),
        (
            TRICHLORO_TRIMETHYLPENTASILANE,
            trichloro_trimethylpentasilane_graph(),
            "P-61.11.2",
            "en.iupac2013.p61.11.2",
            "resolved the tied pentasilane numbering by giving low locants to the alphabetically first chloro prefix",
        ),
    ]
}

fn nitro_nitroso_propylguanidine_graph() -> ChemicalGraphV1 {
    // P-61.11.1, printed PDF p. 508:
    // CH3CH2CH2-N(-N=O)-C(=NH)-NH-NO2.
    let atoms = vec![
        atom("guanidine-c", 6, 0, 0),
        atom("imino-n", 7, 0, 1),
        atom("n-parent", 7, 0, 0),
        atom("n-prime", 7, 0, 1),
        atom("nitroso-n", 7, 0, 0),
        atom("nitroso-o", 8, 0, 0),
        atom("nitro-n", 7, 1, 0),
        atom("nitro-o-double", 8, 0, 0),
        atom("nitro-o-minus", 8, -1, 0),
        atom("propyl-c1", 6, 0, 2),
        atom("propyl-c2", 6, 0, 2),
        atom("propyl-c3", 6, 0, 3),
    ];
    graph(
        atoms,
        vec![
            bond("b1", "guanidine-c", "imino-n", BondKind::Double),
            bond("b2", "guanidine-c", "n-parent", BondKind::Single),
            bond("b3", "guanidine-c", "n-prime", BondKind::Single),
            bond("b4", "n-parent", "nitroso-n", BondKind::Single),
            bond("b5", "nitroso-n", "nitroso-o", BondKind::Double),
            bond("b6", "n-prime", "nitro-n", BondKind::Single),
            bond("b7", "nitro-n", "nitro-o-double", BondKind::Double),
            bond("b8", "nitro-n", "nitro-o-minus", BondKind::Single),
            bond("b9", "n-parent", "propyl-c1", BondKind::Single),
            bond("b10", "propyl-c1", "propyl-c2", BondKind::Single),
            bond("b11", "propyl-c2", "propyl-c3", BondKind::Single),
        ],
    )
}

fn trichloro_trimethylpentasilane_graph() -> ChemicalGraphV1 {
    // P-61.11.2, printed PDF p. 508:
    // Cl3Si-SiH2-SiH2-SiH2-Si(CH3)3.
    let mut atoms = (1..=5)
        .map(|locant| {
            let hydrogens = if (2..=4).contains(&locant) { 2 } else { 0 };
            atom(&format!("si{locant}"), 14, 0, hydrogens)
        })
        .collect::<Vec<_>>();
    for locant in 1..=3 {
        atoms.push(atom(&format!("cl{locant}"), 17, 0, 0));
        atoms.push(atom(&format!("methyl{locant}"), 6, 0, 3));
    }
    let mut bonds = vec![
        bond("si-chain-1", "si1", "si2", BondKind::Single),
        bond("si-chain-2", "si2", "si3", BondKind::Single),
        bond("si-chain-3", "si3", "si4", BondKind::Single),
        bond("si-chain-4", "si4", "si5", BondKind::Single),
    ];
    for locant in 1..=3 {
        bonds.push(bond(
            &format!("si1-cl{locant}"),
            "si1",
            &format!("cl{locant}"),
            BondKind::Single,
        ));
        bonds.push(bond(
            &format!("si5-methyl{locant}"),
            "si5",
            &format!("methyl{locant}"),
            BondKind::Single,
        ));
    }
    graph(atoms, bonds)
}

fn graph(atoms: Vec<AtomV1>, bonds: Vec<BondV1>) -> ChemicalGraphV1 {
    let component_atoms = atoms.iter().map(|atom| atom.id.clone()).collect();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: component_atoms,
            count: 1,
        }],
        assumptions: Vec::<GraphAssumptionV1>::new(),
    }
}

fn atom(id: &str, atomic_number: u8, formal_charge: i16, implicit_hydrogens: u8) -> AtomV1 {
    AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge,
        radical: RadicalState::None,
        implicit_hydrogens,
    }
}

fn bond(id: &str, left: &str, right: &str, kind: BondKind) -> BondV1 {
    BondV1 {
        id: id.into(),
        atoms: [left.into(), right.into()],
        kind,
        dative_direction: None,
    }
}

fn result(name: &str, section: &str, rule_id: &str, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: rule_id.into(),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn invalid(message: impl ToString) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.to_string(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-61.11 senior-parent polyfunctional source constructions".into(),
    }
}
