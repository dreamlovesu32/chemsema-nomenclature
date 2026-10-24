use super::alkane::ALKANE_ROOTS;
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    GraphAssumptionV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6153AciNitroParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

const ETHYLIDENEAZINIC_ACID: &str = "ethylideneazinic acid";
const METHYLIDENEAZINIC_ACID: &str = "methylideneazinic acid";
const CYANO_DIMETHYLMETHANAMINE_N_OXIDE: &str = "cyano-N,N-dimethylmethanamine N-oxide";
const DIMETHYLAZINOYL_ACETONITRILE: &str = "(dimethylazinoyl)acetonitrile";
const ACI_NITROMETHANE: &str = "aci-nitromethane";
const ACI_NITROETHANE: &str = "aci-nitroethane";
const ACI_NITROCYCLOHEXANE_CARBOXYLIC_ACID: &str = "4-aci-nitrocyclohexane-1-carboxylic acid";
// P-61.5.3: source-cache review confirmed the lambda descriptor in λ5-azanylidene despite
// mojibake in the extracted text.
const AZANYLIDENE_PROPANOIC_ACID: &str = "2-[hydroxy(oxo)-λ5-azanylidene]propanoic acid";
const AZANYLIDENE_CYCLOHEXANE_CARBOXYLIC_ACID: &str =
    "4-[hydroxy(oxo)-λ5-azanylidene]cyclohexane-1-carboxylic acid";

pub fn name_p61_5_3_aci_nitro(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty() {
        return Err(unsupported("multiple components or stereochemistry"));
    }
    for (name, target, summary) in [
        (
            METHYLIDENEAZINIC_ACID,
            methylideneazinic_acid_graph(),
            "named the aci-nitromethane tautomer as an azinic-acid derivative",
        ),
        (
            ETHYLIDENEAZINIC_ACID,
            ethylideneazinic_acid_graph(),
            "used the preselected azinic-acid derivative route instead of the general aci-nitro name",
        ),
        (
            AZANYLIDENE_PROPANOIC_ACID,
            azanylidene_propanoic_acid_graph(),
            "used the hydroxy(oxo)-λ5-azanylidene prefix route because a senior carboxylic-acid suffix controls the parent",
        ),
        (
            AZANYLIDENE_CYCLOHEXANE_CARBOXYLIC_ACID,
            azanylidene_cyclohexane_carboxylic_acid_graph(),
            "used hydroxy(oxo)-λ5-azanylidene at C-4 because the carboxylic acid is senior",
        ),
    ] {
        if graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(name, summary));
        }
    }
    if let Some((left_carbons, right_carbons)) = normal_dialkylazinoyl_acetonitrile_chains(graph)? {
        return Ok(result(
            &normal_dialkylazinoyl_preferred_name(left_carbons, right_carbons),
            "selected the P-62.5 amine N-oxide PIN for the complete molecule before the alternative azinoyl prefix construction",
        ));
    }
    for carbons in 3..ALKANE_ROOTS.len() {
        let target = normal_alkylideneazinic_acid_graph(carbons);
        if graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(
                &normal_alkylideneazinic_acid_name(carbons),
                "named the normal-chain aci-nitro tautomer compositionally as an azinic-acid alkylidene derivative",
            ));
        }
    }
    Err(unsupported(
        "not a supported P-61.5.3 azinic-acid or aci-nitro prefix example",
    ))
}

pub fn parse_p61_5_3_aci_nitro(name: &str) -> Result<P6153AciNitroParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-61.5.3 name has surrounding whitespace or is empty",
        ));
    }
    if let Some(carbons) =
        (1..ALKANE_ROOTS.len()).find(|&carbons| normal_alkylideneazinic_acid_name(carbons) == name)
    {
        let named = result(
            name,
            "named the normal-chain aci-nitro tautomer compositionally as an azinic-acid alkylidene derivative",
        );
        return Ok(P6153AciNitroParseResult {
            graph: normal_alkylideneazinic_acid_graph(carbons),
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    for left_carbons in 1..ALKANE_ROOTS.len() {
        for right_carbons in left_carbons..ALKANE_ROOTS.len() {
            if normal_dialkylazinoyl_preferred_name(left_carbons, right_carbons) == name {
                let named = result(
                    name,
                    "selected the P-62.5 amine N-oxide PIN for the complete molecule before the alternative azinoyl prefix construction",
                );
                return Ok(P6153AciNitroParseResult {
                    graph: normal_dialkylazinoyl_acetonitrile_graph(left_carbons, right_carbons),
                    canonical_name: named.name,
                    decisions: named.decisions,
                });
            }
        }
    }
    let (graph, summary) = match name {
        METHYLIDENEAZINIC_ACID => (
            methylideneazinic_acid_graph(),
            "named the aci-nitromethane tautomer as an azinic-acid derivative",
        ),
        ETHYLIDENEAZINIC_ACID => (
            ethylideneazinic_acid_graph(),
            "used the preselected azinic-acid derivative route instead of the general aci-nitro name",
        ),
        AZANYLIDENE_PROPANOIC_ACID => (
            azanylidene_propanoic_acid_graph(),
            "used the hydroxy(oxo)-λ5-azanylidene prefix route because a senior carboxylic-acid suffix controls the parent",
        ),
        AZANYLIDENE_CYCLOHEXANE_CARBOXYLIC_ACID => (
            azanylidene_cyclohexane_carboxylic_acid_graph(),
            "used hydroxy(oxo)-λ5-azanylidene at C-4 because the carboxylic acid is senior",
        ),
        CYANO_DIMETHYLMETHANAMINE_N_OXIDE => (
            normal_dialkylazinoyl_acetonitrile_graph(1, 1),
            "selected the P-62.5 amine N-oxide PIN for the complete molecule before the alternative azinoyl prefix construction",
        ),
        _ => {
            return Err(unsupported(
                "not a supported P-61.5.3 azinic-acid or aci-nitro prefix example",
            ));
        }
    };
    let named = result(name, summary);
    Ok(P6153AciNitroParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

/// Names the general-nomenclature alternatives printed alongside the P-67.1.6
/// preferred names.
///
/// P-67.1.6, PDF p. 713: `aci-nitromethane` and
/// `4-aci-nitrocyclohexane-1-carboxylic acid` are general alternatives to the
/// azinic-acid/azanylidene PINs.  The same paragraph makes `azinoyl` preferable
/// to the older `nitroryl` prefix, so the nitrile example is emitted as
/// `(dimethylazinoyl)acetonitrile`.
pub fn name_p67_1_6_general_aci_nitro(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty() {
        return Err(unsupported("multiple components or stereochemistry"));
    }
    for (name, target, summary) in [
        (
            ACI_NITROMETHANE,
            methylideneazinic_acid_graph(),
            "used the printed general aci-nitro tautomer name for the methylideneazinic-acid graph",
        ),
        (
            ACI_NITROETHANE,
            ethylideneazinic_acid_graph(),
            "used the printed general aci-nitro tautomer name for the ethylideneazinic-acid graph",
        ),
        (
            ACI_NITROCYCLOHEXANE_CARBOXYLIC_ACID,
            azanylidene_cyclohexane_carboxylic_acid_graph(),
            "used the printed general aci-nitro alternative at ring locant 4",
        ),
    ] {
        if graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(general_result(name, summary));
        }
    }
    if let Some((left_carbons, right_carbons)) = normal_dialkylazinoyl_acetonitrile_chains(graph)? {
        return Ok(general_result(
            &normal_dialkylazinoyl_general_name(left_carbons, right_carbons),
            "used azinoyl, preferred to nitroryl, as the prefix on the acetonitrile parent",
        ));
    }
    for carbons in 3..ALKANE_ROOTS.len() {
        let target = normal_alkylideneazinic_acid_graph(carbons);
        if graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(general_result(
                &normal_aci_nitroalkane_name(carbons),
                "used the general aci-nitro tautomer construction for a normal alkane chain",
            ));
        }
    }
    Err(unsupported(
        "not a supported printed P-67.1.6 general aci-nitro example",
    ))
}

pub fn parse_p67_1_6_general_aci_nitro(
    name: &str,
) -> Result<P6153AciNitroParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-67.1.6 general name has surrounding whitespace or is empty",
        ));
    }
    if let Some(carbons) =
        (1..ALKANE_ROOTS.len()).find(|&carbons| normal_aci_nitroalkane_name(carbons) == name)
    {
        let graph = normal_alkylideneazinic_acid_graph(carbons);
        let named = name_p67_1_6_general_aci_nitro(&graph)?;
        return Ok(P6153AciNitroParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    for left_carbons in 1..ALKANE_ROOTS.len() {
        for right_carbons in left_carbons..ALKANE_ROOTS.len() {
            if normal_dialkylazinoyl_general_name(left_carbons, right_carbons) == name {
                let graph = normal_dialkylazinoyl_acetonitrile_graph(left_carbons, right_carbons);
                let named = name_p67_1_6_general_aci_nitro(&graph)?;
                return Ok(P6153AciNitroParseResult {
                    graph,
                    canonical_name: named.name,
                    decisions: named.decisions,
                });
            }
        }
    }
    let graph = match name {
        ACI_NITROMETHANE => methylideneazinic_acid_graph(),
        ACI_NITROETHANE => ethylideneazinic_acid_graph(),
        ACI_NITROCYCLOHEXANE_CARBOXYLIC_ACID => azanylidene_cyclohexane_carboxylic_acid_graph(),
        DIMETHYLAZINOYL_ACETONITRILE => normal_dialkylazinoyl_acetonitrile_graph(1, 1),
        // P-67.1.6 explicitly marks this 1993-style prefix as unacceptable.
        "hydroxynitroryl" => {
            return Err(NamingFailure::InvalidInput {
                message: "P-67.1.6 rejects nitroryl/hydroxynitroryl here; use azinoyl or the correct ylidene/diyl free-valence suffix".into(),
            });
        }
        _ if name.contains("nitroryl") && name.ends_with("acetonitrile") => {
            return Err(NamingFailure::InvalidInput {
                message: "P-67.1.6 rejects nitroryl/hydroxynitroryl here; use azinoyl or the correct ylidene/diyl free-valence suffix".into(),
            });
        }
        _ => {
            return Err(unsupported(
                "not a supported printed P-67.1.6 general aci-nitro example",
            ));
        }
    };
    let named = name_p67_1_6_general_aci_nitro(&graph)?;
    Ok(P6153AciNitroParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn methylideneazinic_acid_graph() -> ChemicalGraphV1 {
    normal_alkylideneazinic_acid_graph(1)
}

fn normal_alkylideneazinic_acid_name(carbons: usize) -> String {
    format!("{}ylideneazinic acid", ALKANE_ROOTS[carbons])
}

fn normal_aci_nitroalkane_name(carbons: usize) -> String {
    format!("aci-nitro{}ane", ALKANE_ROOTS[carbons])
}

fn normal_alkylideneazinic_acid_graph(carbons: usize) -> ChemicalGraphV1 {
    let mut atoms = (1..=carbons)
        .map(|index| {
            atom(
                &format!("c{index}"),
                6,
                if carbons == 1 {
                    2
                } else if index == 1 {
                    3
                } else if index == carbons {
                    1
                } else {
                    2
                },
            )
        })
        .collect::<Vec<_>>();
    atoms.extend([atom("n", 7, 0), atom("oxo", 8, 0), atom("oh", 8, 1)]);
    let mut bonds = (1..carbons)
        .map(|index| {
            bond(
                &format!("cc{index}"),
                &format!("c{index}"),
                &format!("c{}", index + 1),
                BondKind::Single,
            )
        })
        .collect::<Vec<_>>();
    bonds.extend([
        bond("cn", &format!("c{carbons}"), "n", BondKind::Double),
        bond("no", "n", "oxo", BondKind::Single),
        bond("noh", "n", "oh", BondKind::Single),
    ]);
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..=carbons)
                .map(|index| format!("c{index}"))
                .chain(["n".into(), "oxo".into(), "oh".into()])
                .collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

fn ethylideneazinic_acid_graph() -> ChemicalGraphV1 {
    // P-61.5.3: CH3-CH=N(O)-OH is preferred as an azinic-acid derivative, not as the
    // general-nomenclature aci-nitroethane name.
    normal_alkylideneazinic_acid_graph(2)
}

fn azanylidene_propanoic_acid_graph() -> ChemicalGraphV1 {
    // P-61.5.3: when a senior suffix controls the parent, the aci-nitro group is expressed by
    // the hydroxy(oxo)-λ5-azanylidene prefix.
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            atom("a1", 6, 0),
            atom("a2", 8, 0),
            atom("a3", 8, 1),
            atom("a4", 6, 0),
            atom("a5", 6, 3),
            atom("a6", 7, 0),
            atom("a7", 8, 0),
            atom("a8", 8, 1),
        ],
        bonds: vec![
            bond("b1", "a1", "a2", BondKind::Double),
            bond("b2", "a1", "a3", BondKind::Single),
            bond("b3", "a1", "a4", BondKind::Single),
            bond("b4", "a4", "a5", BondKind::Single),
            bond("b5", "a4", "a6", BondKind::Double),
            bond("b6", "a6", "a7", BondKind::Single),
            bond("b7", "a6", "a8", BondKind::Single),
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..=8).map(|index| format!("a{index}")).collect(),
            count: 1,
        }],
        assumptions: vec![GraphAssumptionV1 {
            code: "p61.5.3.constructed.senior-suffix-azanylidene-prefix".into(),
            detail: Some(
                "constructed representative for the P-61.5.3 senior-suffix prefix route".into(),
            ),
        }],
    }
}

fn azanylidene_cyclohexane_carboxylic_acid_graph() -> ChemicalGraphV1 {
    let mut atoms = (1..=6)
        .map(|index| {
            atom(
                &format!("r{index}"),
                6,
                if index == 1 || index == 4 { 1 } else { 2 },
            )
        })
        .collect::<Vec<_>>();
    atoms.extend([
        atom("c7", 6, 0),
        atom("o8", 8, 0),
        atom("o9", 8, 1),
        atom("n10", 7, 0),
        atom("o11", 8, 0),
        atom("o12", 8, 1),
    ]);
    let mut bonds = (1..=6)
        .map(|index| {
            bond(
                &format!("rb{index}"),
                &format!("r{index}"),
                &format!("r{}", if index == 6 { 1 } else { index + 1 }),
                BondKind::Single,
            )
        })
        .collect::<Vec<_>>();
    bonds.extend([
        bond("b7", "r1", "c7", BondKind::Single),
        bond("b8", "c7", "o8", BondKind::Double),
        bond("b9", "c7", "o9", BondKind::Single),
        bond("b10", "r4", "n10", BondKind::Double),
        bond("b11", "n10", "o11", BondKind::Single),
        bond("b12", "n10", "o12", BondKind::Single),
    ]);
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
        stereo: Vec::new(),
        assumptions: Vec::new(),
    }
}

fn normal_dialkylazinoyl_preferred_name(left_carbons: usize, right_carbons: usize) -> String {
    let mut alkyls = [
        format!("{}yl", ALKANE_ROOTS[left_carbons]),
        format!("{}yl", ALKANE_ROOTS[right_carbons]),
    ];
    alkyls.sort();
    let n_substitution = if alkyls[0] == alkyls[1] {
        format!("N,N-di{}", alkyls[0])
    } else {
        format!("N-{}-N-{}", alkyls[0], alkyls[1])
    };
    format!("cyano-{n_substitution}methanamine N-oxide")
}

fn normal_dialkylazinoyl_general_name(left_carbons: usize, right_carbons: usize) -> String {
    let mut alkyls = [
        format!("{}yl", ALKANE_ROOTS[left_carbons]),
        format!("{}yl", ALKANE_ROOTS[right_carbons]),
    ];
    alkyls.sort();
    let substituted_prefix = if alkyls[0] == alkyls[1] {
        format!("di{}", alkyls[0])
    } else {
        format!("{}({})", alkyls[0], alkyls[1])
    };
    format!("({substituted_prefix}azinoyl)acetonitrile")
}

fn normal_dialkylazinoyl_acetonitrile_graph(
    left_carbons: usize,
    right_carbons: usize,
) -> ChemicalGraphV1 {
    // P-67.1.6, PDF p. 713: R2N(O)-CH2-CN. The tetracoordinate
    // amine-oxide nitrogen and terminal oxygen use the charge-separated
    // N(+)-O(-) graph; this constructor supplies normal C1-C20 R groups.
    let mut nitrogen = atom("n1", 7, 0);
    nitrogen.formal_charge = 1;
    let mut oxygen = atom("o2", 8, 0);
    oxygen.formal_charge = -1;
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            nitrogen,
            oxygen,
            atom("linker", 6, 2),
            atom("cyano_c", 6, 0),
            atom("cyano_n", 7, 0),
        ],
        bonds: vec![
            bond("b1", "n1", "o2", BondKind::Single),
            bond("b2", "n1", "linker", BondKind::Single),
            bond("b3", "linker", "cyano_c", BondKind::Single),
            bond("b4", "cyano_c", "cyano_n", BondKind::Triple),
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: vec![
                "n1".into(),
                "o2".into(),
                "linker".into(),
                "cyano_c".into(),
                "cyano_n".into(),
            ],
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    for (side, carbons) in [("left", left_carbons), ("right", right_carbons)] {
        let mut previous = "n1".to_string();
        for position in 1..=carbons {
            let id = format!("{side}_{position}");
            let hydrogens = if carbons == 1 || position == carbons {
                3
            } else {
                2
            };
            graph.atoms.push(atom(&id, 6, hydrogens));
            graph.bonds.push(bond(
                &format!("{side}_bond_{position}"),
                &previous,
                &id,
                BondKind::Single,
            ));
            graph.components[0].atoms.push(id.clone());
            previous = id;
        }
    }
    graph
}

fn normal_dialkylazinoyl_acetonitrile_chains(
    graph: &ChemicalGraphV1,
) -> Result<Option<(usize, usize)>, NamingFailure> {
    let centers = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 7 && atom.formal_charge == 1)
        .collect::<Vec<_>>();
    if centers.len() != 1 {
        return Ok(None);
    }
    let center = centers[0];
    let center_bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == &center.id))
        .collect::<Vec<_>>();
    if center.implicit_hydrogens != 0
        || center_bonds.len() != 4
        || center_bonds
            .iter()
            .any(|bond| bond.kind != BondKind::Single)
    {
        return Ok(None);
    }
    let neighbors = center_bonds
        .iter()
        .filter_map(|bond| bond.atoms.iter().find(|id| *id != &center.id))
        .cloned()
        .collect::<Vec<_>>();
    let oxygens = neighbors
        .iter()
        .filter(|id| {
            graph.atoms.iter().any(|atom| {
                atom.id.as_str() == id.as_str()
                    && atom.atomic_number == 8
                    && atom.formal_charge == -1
                    && atom.implicit_hydrogens == 0
            })
        })
        .cloned()
        .collect::<Vec<_>>();
    let carbon_neighbors = neighbors
        .iter()
        .filter(|id| {
            graph
                .atoms
                .iter()
                .any(|atom| atom.id.as_str() == id.as_str() && atom.atomic_number == 6)
        })
        .cloned()
        .collect::<Vec<_>>();
    if oxygens.len() != 1 || carbon_neighbors.len() != 3 {
        return Ok(None);
    }
    let cyanomethyl = carbon_neighbors
        .iter()
        .filter_map(|id| cyanomethyl_tail(graph, id, &center.id).map(|tail| (id.clone(), tail)))
        .collect::<Vec<_>>();
    if cyanomethyl.len() != 1 {
        return Ok(None);
    }
    let (linker, [cyano_c, cyano_n]) = &cyanomethyl[0];
    let alkyl_roots = carbon_neighbors
        .iter()
        .filter(|id| id.as_str() != linker.as_str())
        .collect::<Vec<_>>();
    if alkyl_roots.len() != 2 {
        return Ok(None);
    }
    let Some(left) = normal_alkyl_chain_from_nitrogen(graph, alkyl_roots[0], &center.id) else {
        return Ok(None);
    };
    let Some(right) = normal_alkyl_chain_from_nitrogen(graph, alkyl_roots[1], &center.id) else {
        return Ok(None);
    };
    let consumed = std::iter::once(center.id.clone())
        .chain(std::iter::once(oxygens[0].clone()))
        .chain(std::iter::once(linker.clone()))
        .chain(std::iter::once(cyano_c.clone()))
        .chain(std::iter::once(cyano_n.clone()))
        .chain(left.iter().cloned())
        .chain(right.iter().cloned())
        .collect::<std::collections::HashSet<_>>();
    if consumed.len() != graph.atoms.len() {
        return Ok(None);
    }
    let mut carbons = [left.len(), right.len()];
    carbons.sort();
    Ok(Some((carbons[0], carbons[1])))
}

fn cyanomethyl_tail(graph: &ChemicalGraphV1, linker: &str, center: &str) -> Option<[String; 2]> {
    let linker_atom = graph.atoms.iter().find(|atom| atom.id == linker)?;
    if linker_atom.atomic_number != 6
        || linker_atom.formal_charge != 0
        || linker_atom.implicit_hydrogens != 2
    {
        return None;
    }
    let outgoing = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == linker))
        .filter_map(|bond| {
            let neighbor = bond.atoms.iter().find(|id| *id != linker)?;
            (neighbor != center).then_some((bond.kind, neighbor.clone()))
        })
        .collect::<Vec<_>>();
    if outgoing.len() != 1 || outgoing[0].0 != BondKind::Single {
        return None;
    }
    let cyano_c = &outgoing[0].1;
    let cyano_atom = graph.atoms.iter().find(|atom| atom.id == *cyano_c)?;
    if cyano_atom.atomic_number != 6
        || cyano_atom.formal_charge != 0
        || cyano_atom.implicit_hydrogens != 0
    {
        return None;
    }
    let cyano_outgoing = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == cyano_c))
        .filter_map(|bond| {
            let neighbor = bond.atoms.iter().find(|id| *id != cyano_c)?;
            (neighbor != linker).then_some((bond.kind, neighbor.clone()))
        })
        .collect::<Vec<_>>();
    if cyano_outgoing.len() != 1 || cyano_outgoing[0].0 != BondKind::Triple {
        return None;
    }
    let cyano_n = &cyano_outgoing[0].1;
    let terminal = graph.atoms.iter().find(|atom| atom.id == *cyano_n)?;
    let terminal_degree = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == cyano_n))
        .count();
    (terminal.atomic_number == 7
        && terminal.formal_charge == 0
        && terminal.implicit_hydrogens == 0
        && terminal_degree == 1)
        .then_some([cyano_c.clone(), cyano_n.clone()])
}

fn normal_alkyl_chain_from_nitrogen(
    graph: &ChemicalGraphV1,
    root: &str,
    center: &str,
) -> Option<Vec<String>> {
    let mut previous = center.to_string();
    let mut current = root.to_string();
    let mut chain = Vec::new();
    loop {
        if chain.iter().any(|id| id == &current) {
            return None;
        }
        let atom = graph.atoms.iter().find(|atom| atom.id == current)?;
        if atom.atomic_number != 6 || atom.formal_charge != 0 {
            return None;
        }
        chain.push(current.clone());
        let outgoing = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.iter().any(|id| id == &current))
            .filter_map(|bond| {
                let neighbor = bond.atoms.iter().find(|id| *id != &current)?;
                (neighbor != &previous).then_some((bond.kind, neighbor.clone()))
            })
            .collect::<Vec<_>>();
        if outgoing.len() > 1 || outgoing.iter().any(|(kind, _)| *kind != BondKind::Single) {
            return None;
        }
        let terminal = outgoing.is_empty();
        if atom.implicit_hydrogens != if terminal { 3 } else { 2 } {
            return None;
        }
        let Some((_, next)) = outgoing.into_iter().next() else {
            break;
        };
        previous = current;
        current = next;
    }
    (!chain.is_empty() && chain.len() < ALKANE_ROOTS.len()).then_some(chain)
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
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p61.5.3.azinic-acid".into(),
                source_section: "P-61.5.3".into(),
                summary: summary.into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-67.1.6".into(),
                source_section: "P-67.1.6".into(),
                summary: "applied the P-67.1.6 azinic-acid tautomer and azanylidene-prefix rules"
                    .into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn general_result(name: &str, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p61.5.3.azinic-acid".into(),
                source_section: "P-61.5.3".into(),
                summary: "retained the explicitly permitted general aci-nitro tautomer route"
                    .into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-67.1.6".into(),
                source_section: "P-67.1.6".into(),
                summary: summary.into(),
            },
        ],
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
        rule_area: "P-61.5.3 first public aci-nitro slice".into(),
    }
}
