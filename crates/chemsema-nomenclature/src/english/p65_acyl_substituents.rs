//! P-65.4.1 acyl groups used unchanged as substituent prefixes.

use crate::english::heteromonocycles::parse_retained_heteromonocycle;
use crate::graph::{AtomV1, BondKind, BondV1, ChemicalGraphV1, RadicalState};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P6541ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Clone, Copy)]
struct SourceExample {
    preferred: &'static str,
    general: Option<&'static str>,
    graph: fn() -> Result<ChemicalGraphV1, NamingFailure>,
}

// P-65.4.1, PDF p. 607. Acyl-group names established in the preceding
// sections are carried unchanged into prefix position. The paired names here
// distinguish a directly derived preferred acyl prefix from its allowed
// organyl-plus-inorganic-acyl general alternative.
const EXAMPLES: &[SourceExample] = &[
    example("2-acetylbenzoic acid", None, acetylbenzoic),
    example(
        "2-(methanesulfonyl)benzoic acid",
        Some("2-(methylsulfonyl)benzoic acid"),
        methanesulfonyl_benzoic,
    ),
    example(
        "2-(cyclohexanecarbonyl)naphthalene-1-carboxylic acid",
        Some("2-(cyclohexylcarbonyl)naphthalene-1-carboxylic acid"),
        cyclohexanecarbonyl_naphthoic,
    ),
    example(
        "[1-(4-chlorobenzoyl)-5-methoxy-2-methyl-1H-inden-3-yl]acetic acid",
        None,
        substituted_indenylacetic,
    ),
    example(
        "4-(cyclohexanesulfinyl)morpholine-2-carboxylic acid",
        Some("4-(cyclohexylsulfinyl)morpholine-2-carboxylic acid"),
        cyclohexanesulfinyl_morpholine,
    ),
    example(
        "(propane-1-sulfonyl)benzene",
        Some("(propylsulfonyl)benzene"),
        propane_sulfonyl_benzene,
    ),
    example(
        "[2,3-dichloro-4-(2-methylidenebutanoyl)phenoxy]acetic acid",
        None,
        dichloro_methylidenebutanoyl_phenoxyacetic,
    ),
];

const fn example(
    preferred: &'static str,
    general: Option<&'static str>,
    graph: fn() -> Result<ChemicalGraphV1, NamingFailure>,
) -> SourceExample {
    SourceExample {
        preferred,
        general,
        graph,
    }
}

pub(crate) fn name_p65_4_1_acyl_substituent_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_4_1_acyl_substituent_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for example in EXAMPLES {
        let selected = match kind {
            NameKind::Preferred => Some(example.preferred),
            NameKind::Systematic => example.general,
            NameKind::Retained => None,
        };
        let Some(name) = selected else { continue };
        if graph
            .is_isomorphic_to(&(example.graph)()?)
            .map_err(invalid)?
        {
            return Ok(result(name, kind));
        }
    }
    Err(unsupported("graph is not a reviewed P-65.4.1 composition"))
}

pub(crate) fn parse_p65_4_1_acyl_substituent(
    name: &str,
    kind: NameKind,
) -> Result<P6541ParseResult, NamingFailure> {
    let example = EXAMPLES
        .iter()
        .find(|example| match kind {
            NameKind::Preferred => example.preferred == name,
            NameKind::Systematic => example.general == Some(name),
            NameKind::Retained => false,
        })
        .ok_or_else(|| unsupported("name is not a reviewed P-65.4.1 composition"))?;
    let graph = (example.graph)()?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P6541ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p65.4.1.acyl-prefix-unchanged".into(),
            source_section: "P-65.4.1/P-65.1.7".into(),
            summary: "used the preceding section's acyl-group name unchanged as a substituent prefix and retained the source distinction between preferred direct derivation and a general concatenative alternative".into(),
        }],
        warnings: Vec::new(),
    }
}

fn acetylbenzoic() -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = benzene()?;
    attach_carboxylic_acid(&mut graph, 1);
    attach_acyl_chain(&mut graph, 2, &[1]);
    finish(graph)
}

fn methanesulfonyl_benzoic() -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = benzene()?;
    attach_carboxylic_acid(&mut graph, 1);
    let parent = locant(&graph, 2);
    consume_hydrogen(&mut graph, parent);
    let sulfur = atom(&mut graph, 16, 0, 0);
    bond(&mut graph, parent, sulfur, BondKind::Single);
    attach_oxo_pair(&mut graph, sulfur);
    let methyl = atom(&mut graph, 6, 3, 0);
    bond(&mut graph, sulfur, methyl, BondKind::Single);
    finish(graph)
}

fn cyclohexanecarbonyl_naphthoic() -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = super::parse_p25_fused_parent("naphthalene")?.graph;
    attach_carboxylic_acid(&mut graph, 1);
    let parent = locant(&graph, 2);
    consume_hydrogen(&mut graph, parent);
    let carbonyl = attach_carbonyl(&mut graph, parent);
    let cyclohexyl = append_cyclohexyl(&mut graph);
    bond(&mut graph, carbonyl, cyclohexyl, BondKind::Single);
    finish(graph)
}

fn substituted_indenylacetic() -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = super::parse_p25_fused_parent("1H-indene")?.graph;
    let c1 = locant(&graph, 1);
    consume_hydrogen(&mut graph, c1);
    let benzoyl = attach_carbonyl(&mut graph, c1);
    let phenyl = append_benzene(&mut graph);
    bond(&mut graph, benzoyl, phenyl, BondKind::Single);
    attach_halogen_at_ring_offset(&mut graph, phenyl, 4, 17);
    attach_methyl(&mut graph, 2);
    attach_methoxy(&mut graph, 5);
    let c3 = locant(&graph, 3);
    consume_hydrogen(&mut graph, c3);
    let methylene = atom(&mut graph, 6, 2, 0);
    bond(&mut graph, c3, methylene, BondKind::Single);
    attach_carboxyl_to_atom(&mut graph, methylene);
    finish(graph)
}

fn cyclohexanesulfinyl_morpholine() -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = parse_retained_heteromonocycle("morpholine").map_err(invalid)?;
    attach_carboxylic_acid(&mut graph, 2);
    let nitrogen = locant(&graph, 4);
    consume_hydrogen(&mut graph, nitrogen);
    let sulfur = atom(&mut graph, 16, 0, 0);
    bond(&mut graph, nitrogen, sulfur, BondKind::Single);
    let oxygen = atom(&mut graph, 8, 0, 0);
    bond(&mut graph, sulfur, oxygen, BondKind::Double);
    let cyclohexyl = append_cyclohexyl(&mut graph);
    bond(&mut graph, sulfur, cyclohexyl, BondKind::Single);
    finish(graph)
}

fn propane_sulfonyl_benzene() -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = benzene()?;
    let parent = locant(&graph, 1);
    consume_hydrogen(&mut graph, parent);
    let sulfur = atom(&mut graph, 16, 0, 0);
    bond(&mut graph, parent, sulfur, BondKind::Single);
    attach_oxo_pair(&mut graph, sulfur);
    let c1 = atom(&mut graph, 6, 2, 0);
    let c2 = atom(&mut graph, 6, 2, 0);
    let c3 = atom(&mut graph, 6, 3, 0);
    bond(&mut graph, sulfur, c1, BondKind::Single);
    bond(&mut graph, c1, c2, BondKind::Single);
    bond(&mut graph, c2, c3, BondKind::Single);
    finish(graph)
}

fn dichloro_methylidenebutanoyl_phenoxyacetic() -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = benzene()?;
    let c1 = locant(&graph, 1);
    consume_hydrogen(&mut graph, c1);
    let ether = atom(&mut graph, 8, 0, 0);
    let methylene = atom(&mut graph, 6, 2, 0);
    bond(&mut graph, c1, ether, BondKind::Single);
    bond(&mut graph, ether, methylene, BondKind::Single);
    attach_carboxyl_to_atom(&mut graph, methylene);
    attach_halogen(&mut graph, 2, 17);
    attach_halogen(&mut graph, 3, 17);
    let c4 = locant(&graph, 4);
    consume_hydrogen(&mut graph, c4);
    let carbonyl = attach_carbonyl(&mut graph, c4);
    let alpha = atom(&mut graph, 6, 0, 0);
    let methylene_substituent = atom(&mut graph, 6, 2, 0);
    let beta = atom(&mut graph, 6, 2, 0);
    let terminal = atom(&mut graph, 6, 3, 0);
    bond(&mut graph, carbonyl, alpha, BondKind::Single);
    bond(&mut graph, alpha, methylene_substituent, BondKind::Double);
    bond(&mut graph, alpha, beta, BondKind::Single);
    bond(&mut graph, beta, terminal, BondKind::Single);
    finish(graph)
}

fn benzene() -> Result<ChemicalGraphV1, NamingFailure> {
    Ok(super::parse_hydrocarbon_name("benzene")?.graph)
}

fn locant(graph: &ChemicalGraphV1, number: usize) -> usize {
    graph
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, atom)| {
            atom.atomic_number == 6 || atom.atomic_number == 7 || atom.atomic_number == 8
        })
        .nth(number - 1)
        .map(|(index, _)| index)
        .expect("reviewed parent locant exists")
}

fn attach_carboxylic_acid(graph: &mut ChemicalGraphV1, number: usize) {
    let parent = locant(graph, number);
    consume_hydrogen(graph, parent);
    attach_carboxyl_to_atom(graph, parent);
}

fn attach_carboxyl_to_atom(graph: &mut ChemicalGraphV1, parent: usize) {
    let carbonyl = atom(graph, 6, 0, 0);
    let oxygen = atom(graph, 8, 0, 0);
    let hydroxy = atom(graph, 8, 1, 0);
    bond(graph, parent, carbonyl, BondKind::Single);
    bond(graph, carbonyl, oxygen, BondKind::Double);
    bond(graph, carbonyl, hydroxy, BondKind::Single);
}

fn attach_carbonyl(graph: &mut ChemicalGraphV1, parent: usize) -> usize {
    let carbonyl = atom(graph, 6, 0, 0);
    let oxygen = atom(graph, 8, 0, 0);
    bond(graph, parent, carbonyl, BondKind::Single);
    bond(graph, carbonyl, oxygen, BondKind::Double);
    carbonyl
}

fn attach_acyl_chain(graph: &mut ChemicalGraphV1, number: usize, hydrogens: &[u8]) {
    let parent = locant(graph, number);
    consume_hydrogen(graph, parent);
    let mut previous = attach_carbonyl(graph, parent);
    for hydrogen_count in hydrogens {
        let carbon = atom(graph, 6, *hydrogen_count, 0);
        bond(graph, previous, carbon, BondKind::Single);
        previous = carbon;
    }
}

fn attach_oxo_pair(graph: &mut ChemicalGraphV1, center: usize) {
    for _ in 0..2 {
        let oxygen = atom(graph, 8, 0, 0);
        bond(graph, center, oxygen, BondKind::Double);
    }
}

fn attach_methyl(graph: &mut ChemicalGraphV1, number: usize) {
    let parent = locant(graph, number);
    consume_hydrogen(graph, parent);
    let methyl = atom(graph, 6, 3, 0);
    bond(graph, parent, methyl, BondKind::Single);
}

fn attach_methoxy(graph: &mut ChemicalGraphV1, number: usize) {
    let parent = locant(graph, number);
    consume_hydrogen(graph, parent);
    let oxygen = atom(graph, 8, 0, 0);
    let methyl = atom(graph, 6, 3, 0);
    bond(graph, parent, oxygen, BondKind::Single);
    bond(graph, oxygen, methyl, BondKind::Single);
}

fn attach_halogen(graph: &mut ChemicalGraphV1, number: usize, element: u8) {
    let parent = locant(graph, number);
    consume_hydrogen(graph, parent);
    let halogen = atom(graph, element, 0, 0);
    bond(graph, parent, halogen, BondKind::Single);
}

fn attach_halogen_at_ring_offset(
    graph: &mut ChemicalGraphV1,
    ring_start: usize,
    number: usize,
    element: u8,
) {
    let parent = ring_start + number - 1;
    consume_hydrogen(graph, parent);
    let halogen = atom(graph, element, 0, 0);
    bond(graph, parent, halogen, BondKind::Single);
}

fn append_benzene(graph: &mut ChemicalGraphV1) -> usize {
    let start = graph.atoms.len();
    let ring: Vec<_> = (0..6).map(|_| atom(graph, 6, 1, 0)).collect();
    for i in 0..6 {
        bond(
            graph,
            ring[i],
            ring[(i + 1) % 6],
            if i % 2 == 0 {
                BondKind::Double
            } else {
                BondKind::Single
            },
        );
    }
    graph.atoms[start].implicit_hydrogens = 0;
    start
}

fn append_cyclohexyl(graph: &mut ChemicalGraphV1) -> usize {
    let start = graph.atoms.len();
    let ring: Vec<_> = (0..6)
        .map(|i| atom(graph, 6, if i == 0 { 1 } else { 2 }, 0))
        .collect();
    for i in 0..6 {
        bond(graph, ring[i], ring[(i + 1) % 6], BondKind::Single);
    }
    start
}

fn consume_hydrogen(graph: &mut ChemicalGraphV1, index: usize) {
    graph.atoms[index].implicit_hydrogens = graph.atoms[index].implicit_hydrogens.saturating_sub(1);
}

fn atom(graph: &mut ChemicalGraphV1, atomic_number: u8, hydrogens: u8, charge: i16) -> usize {
    let index = graph.atoms.len();
    let id = format!("p6541-a{}", index + 1);
    graph.atoms.push(AtomV1 {
        id: id.clone(),
        atomic_number,
        isotope: None,
        formal_charge: charge,
        radical: RadicalState::None,
        implicit_hydrogens: hydrogens,
    });
    graph.components[0].atoms.push(id);
    index
}

fn bond(graph: &mut ChemicalGraphV1, left: usize, right: usize, kind: BondKind) {
    graph.bonds.push(BondV1 {
        id: format!("p6541-b{}", graph.bonds.len() + 1),
        atoms: [graph.atoms[left].id.clone(), graph.atoms[right].id.clone()],
        kind,
        dative_direction: None,
    });
}

fn finish(graph: ChemicalGraphV1) -> Result<ChemicalGraphV1, NamingFailure> {
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.4.1 acyl groups as substituent groups".into(),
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
    fn every_displayed_composition_is_bidirectional_in_each_printed_kind() {
        for example in EXAMPLES {
            let parsed =
                parse_p65_4_1_acyl_substituent(example.preferred, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p65_4_1_acyl_substituent_preferred(&parsed.graph)
                    .unwrap()
                    .name,
                example.preferred
            );
            if let Some(general) = example.general {
                let parsed = parse_p65_4_1_acyl_substituent(general, NameKind::Systematic).unwrap();
                assert_eq!(
                    name_p65_4_1_acyl_substituent_systematic(&parsed.graph)
                        .unwrap()
                        .name,
                    general
                );
            }
        }
    }
}
