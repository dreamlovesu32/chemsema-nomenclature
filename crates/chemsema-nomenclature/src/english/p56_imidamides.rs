//! P-56.3/P-66.4.1 preferred imidamide suffixes on simple hydrocarbon parents.

use crate::graph::{AtomV1, BondKind, BondV1, ChemicalGraphV1, RadicalState};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::alkane::alkane_parent_name;
use super::parser::parse_hydrocarbon_name;

#[derive(Debug)]
pub(crate) struct P56ImidamideParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

pub(crate) fn name_p56_imidamide(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for carbons in 1..=20 {
        let parent = alkane_parent_name(carbons).expect("bounded alkane stem");
        let name = format!("{}imidamide", parent.trim_end_matches('e'));
        let candidate = alkanimidamide_graph(&parent)?;
        if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
            return Ok(result(name));
        }
    }
    for ring_atoms in 3..=20 {
        let alkane = alkane_parent_name(ring_atoms).expect("bounded alkane stem");
        let parent = format!("cyclo{alkane}");
        let name = format!("{parent}carboximidamide");
        let candidate = cycloalkanecarboximidamide_graph(&parent)?;
        if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
            return Ok(result(name));
        }
    }
    Err(NamingFailure::Unsupported {
        feature:
            "graph is not an unsubstituted straight-chain alkanimidamide or cycloalkanecarboximidamide"
                .into(),
        rule_area: "P-56.3/P-66.4.1 imidamide suffix nomenclature".into(),
    })
}

pub(crate) fn parse_p56_imidamide(name: &str) -> Result<P56ImidamideParse, NamingFailure> {
    for carbons in 1..=20 {
        let parent = alkane_parent_name(carbons).expect("bounded alkane stem");
        let canonical_name = format!("{}imidamide", parent.trim_end_matches('e'));
        if name == canonical_name {
            return Ok(parse_result(alkanimidamide_graph(&parent)?, canonical_name));
        }
    }
    for ring_atoms in 3..=20 {
        let alkane = alkane_parent_name(ring_atoms).expect("bounded alkane stem");
        let parent = format!("cyclo{alkane}");
        let canonical_name = format!("{parent}carboximidamide");
        if name == canonical_name {
            return Ok(parse_result(
                cycloalkanecarboximidamide_graph(&parent)?,
                canonical_name,
            ));
        }
    }
    Err(NamingFailure::Unsupported {
        feature: name.into(),
        rule_area: "P-56.3/P-66.4.1 imidamide suffix nomenclature".into(),
    })
}

fn alkanimidamide_graph(parent: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = parse_hydrocarbon_name(parent)?.graph;
    let terminal = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == "a1")
        .ok_or_else(|| invalid("alkane parent has no locant-1 carbon".into()))?;
    // P-56.3: the suffix group is -C(=NH)-NH2. For alkanimidamides the
    // suffix-bearing carbon is part of the selected acyclic parent.
    terminal.implicit_hydrogens = terminal
        .implicit_hydrogens
        .checked_sub(3)
        .ok_or_else(|| invalid("locant-1 carbon cannot carry an imidamide suffix".into()))?;
    append_imidamide_nitrogens(&mut graph, "a1")?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn cycloalkanecarboximidamide_graph(parent: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = parse_hydrocarbon_name(parent)?.graph;
    let attachment = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == "a1")
        .ok_or_else(|| invalid("cycloalkane parent has no locant-1 carbon".into()))?;
    attachment.implicit_hydrogens = attachment
        .implicit_hydrogens
        .checked_sub(1)
        .ok_or_else(|| invalid("ring attachment carbon lacks hydrogen".into()))?;
    graph.atoms.push(atom("im_c", 6, 0));
    graph.components[0].atoms.push("im_c".into());
    graph
        .bonds
        .push(bond("im_parent", "a1", "im_c", BondKind::Single));
    append_imidamide_nitrogens(&mut graph, "im_c")?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn append_imidamide_nitrogens(
    graph: &mut ChemicalGraphV1,
    carbon: &str,
) -> Result<(), NamingFailure> {
    graph.atoms.push(atom("im_n_double", 7, 1));
    graph.atoms.push(atom("im_n_single", 7, 2));
    graph.components[0]
        .atoms
        .extend(["im_n_double".into(), "im_n_single".into()]);
    graph
        .bonds
        .push(bond("im_double", carbon, "im_n_double", BondKind::Double));
    graph
        .bonds
        .push(bond("im_single", carbon, "im_n_single", BondKind::Single));
    Ok(())
}

fn atom(id: &str, atomic_number: u8, implicit_hydrogens: u8) -> AtomV1 {
    AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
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

fn decisions() -> Vec<RuleDecision> {
    vec![
        RuleDecision {
            // P-56.3, PDF p. 461: `imidamide` and `carboximidamide`
            // replace the no-longer-recommended `amidine` and
            // `carboxamidine` suffixes in preferred names.
            rule_id: "en.iupac2013.p-56.3".into(),
            source_section: "P-56.3".into(),
            summary:
                "selected imidamide or carboximidamide instead of the obsolete amidine or carboxamidine suffix"
                    .into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p-66.4.1".into(),
            source_section: "P-66.4.1".into(),
            summary: "expressed the -C(=NH)-NH2 characteristic group by suffix nomenclature"
                .into(),
        },
    ]
}

fn result(name: String) -> NamingResult {
    NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: decisions(),
        warnings: Vec::new(),
    }
}

fn parse_result(graph: ChemicalGraphV1, canonical_name: String) -> P56ImidamideParse {
    P56ImidamideParse {
        graph,
        canonical_name,
        decisions: decisions(),
    }
}

fn invalid(message: String) -> NamingFailure {
    NamingFailure::InvalidInput { message }
}
