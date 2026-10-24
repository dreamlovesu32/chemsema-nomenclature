//! Rule-driven P-25.3.3.3.1 phenalene construction and recognition.

use std::collections::BTreeSet;

use crate::english::advanced::{
    FusedPerimeterLocant, assign_interior_fused_locants, maximum_noncumulative_double_bond_set,
};
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

const PHENALENE_PIN: &str = "1H-phenalene";
const OUTER_LOCANTS: &[&str] = &[
    "1", "2", "3", "3a", "4", "5", "6", "6a", "7", "8", "9", "9a",
];

#[derive(Debug)]
pub(crate) struct P25PhenaleneParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

pub(crate) fn parse_p25_phenalene(name: &str) -> Result<Option<P25PhenaleneParse>, NamingFailure> {
    if name != PHENALENE_PIN {
        return Ok(None);
    }
    Ok(Some(P25PhenaleneParse {
        graph: phenalene_graph().map_err(invalid)?,
        canonical_name: PHENALENE_PIN.into(),
        decisions: decisions(),
    }))
}

pub(crate) fn name_p25_phenalene(
    graph: &ChemicalGraphV1,
) -> Result<Option<NamingResult>, NamingFailure> {
    graph.validate().map_err(invalid)?;
    let candidate = phenalene_graph().map_err(invalid)?;
    if graph.atoms.len() != candidate.atoms.len()
        || graph.bonds.len() != candidate.bonds.len()
        || !graph.is_isomorphic_to(&candidate).map_err(invalid)?
    {
        return Ok(None);
    }
    Ok(Some(NamingResult {
        name: PHENALENE_PIN.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: decisions(),
        warnings: Vec::new(),
    }))
}

fn phenalene_graph() -> Result<ChemicalGraphV1, String> {
    // P-25.3.3.3.1, PDF p. 220: phenalene consists of a twelve-atom
    // perimeter and one interior carbon. The interior atom is one bond from
    // fusion atoms 3a, 6a, and 9a; the lowest such peripheral locant gives
    // the revised interior locant 3a1 rather than the former CAS locant 9b.
    let mut atom_ids = OUTER_LOCANTS
        .iter()
        .map(|locant| format!("p25-phenalene-{locant}"))
        .collect::<Vec<_>>();
    let mut edges = Vec::new();
    for index in 0..OUTER_LOCANTS.len() {
        edges.push((index, (index + 1) % OUTER_LOCANTS.len()));
    }
    let interior = OUTER_LOCANTS.len();
    for fusion_locant in ["3a", "6a", "9a"] {
        let fusion = OUTER_LOCANTS
            .iter()
            .position(|locant| *locant == fusion_locant)
            .expect("declared phenalene fusion locant");
        edges.push((interior, fusion));
    }
    let mut adjacency = vec![Vec::new(); OUTER_LOCANTS.len() + 1];
    for &(left, right) in &edges {
        adjacency[left].push(right);
        adjacency[right].push(left);
    }
    let peripheral_locants = OUTER_LOCANTS
        .iter()
        .enumerate()
        .map(|(atom, value)| {
            let (number, fusion_letter_index) = if let Some(number) = value.strip_suffix('a') {
                (number.parse::<usize>().expect("phenalene locant"), 1)
            } else {
                (value.parse::<usize>().expect("phenalene locant"), 0)
            };
            (
                atom,
                FusedPerimeterLocant {
                    number,
                    fusion_letter_index,
                },
            )
        })
        .collect::<Vec<_>>();
    let assigned = assign_interior_fused_locants(
        &adjacency,
        &peripheral_locants,
        &[interior],
        &vec![usize::MAX; adjacency.len()],
    )?;
    let interior_locant = assigned
        .first()
        .filter(|(atom, _)| *atom == interior)
        .ok_or("P-25.3.3 phenalene interior atom was not assigned")?
        .1
        .render()?;
    atom_ids.push(format!("p25-phenalene-{interior_locant}"));
    // P-25.3.3.1.2(f)/P-25.7.1.1: after the fixed phenalene perimeter
    // numbering, maximize noncumulative double bonds and select the
    // symmetry-equivalent pattern whose saturated peripheral atom has the
    // lowest indicated-H locant. Making atom 1 unavailable leaves twelve
    // atoms, so every other atom—including the interior carbon—is matched.
    let unavailable = BTreeSet::from([0usize]);
    let double_edges = maximum_noncumulative_double_bond_set(atom_ids.len(), &edges, &unavailable)?;
    let double_edges = double_edges.into_iter().collect::<BTreeSet<_>>();
    let mut bonds = Vec::new();
    for (index, &(left, right)) in edges.iter().enumerate() {
        let normalized = if left < right {
            (left, right)
        } else {
            (right, left)
        };
        bonds.push(BondV1 {
            id: format!("p25-phenalene-b{}", index + 1),
            atoms: [atom_ids[left].clone(), atom_ids[right].clone()],
            kind: if double_edges.contains(&normalized) {
                BondKind::Double
            } else {
                BondKind::Single
            },
            dative_direction: None,
        });
    }
    let mut atoms = atom_ids
        .iter()
        .map(|id| AtomV1 {
            id: id.clone(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        })
        .collect::<Vec<_>>();
    for atom in &mut atoms {
        let valence = bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom.id))
            .map(|bond| if bond.kind == BondKind::Double { 2 } else { 1 })
            .sum::<u8>();
        atom.implicit_hydrogens = 4u8
            .checked_sub(valence)
            .ok_or("P-25.3.3 phenalene carbon exceeds valence four")?;
    }
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "p25-phenalene".into(),
            atoms: atom_ids,
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    graph.validate()?;
    Ok(graph)
}

fn decisions() -> Vec<RuleDecision> {
    vec![
        RuleDecision {
            rule_id: "en.iupac2013.p-25.3.3.3.1".into(),
            source_section: "P-25.3.3.3.1".into(),
            summary: "numbered the unique interior carbon from nearest fusion locant 3a as 3a1"
                .into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p-25.3.3.1.2.f".into(),
            source_section: "P-25.3.3.1.2(f)".into(),
            summary: "selected the perimeter direction giving the indicated-hydrogen site locant 1"
                .into(),
        },
    ]
}

fn invalid(message: String) -> NamingFailure {
    NamingFailure::InvalidInput { message }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::smiles::parse_smiles;

    #[test]
    fn generated_phenalene_matches_the_printed_source_graph() {
        let generated = phenalene_graph().unwrap();
        let source = parse_smiles("C1C=CC2=CC=CC3=CC=CC1=C23").unwrap();
        assert!(generated.is_isomorphic_to(&source).unwrap());
        assert_eq!(
            generated
                .atoms
                .iter()
                .find(|atom| atom.id.ends_with("-1"))
                .unwrap()
                .implicit_hydrogens,
            2
        );
        assert_eq!(
            generated
                .atoms
                .iter()
                .find(|atom| atom.id.ends_with("3a1"))
                .unwrap()
                .implicit_hydrogens,
            0
        );
        let parsed = parse_p25_phenalene(PHENALENE_PIN)
            .unwrap()
            .expect("P-25.3.3 phenalene route");
        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        reordered.components[0].atoms.reverse();
        assert_eq!(
            name_p25_phenalene(&reordered)
                .unwrap()
                .expect("topology-recognized phenalene")
                .name,
            PHENALENE_PIN
        );
        assert!(parse_p25_phenalene("9bH-phenalene").unwrap().is_none());
    }
}
