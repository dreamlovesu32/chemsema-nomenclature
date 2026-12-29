//! Graph-backed P-67.1.3 salts, esters, and anhydrides.
//!
//! This module is separate from the mononuclear parent/replacement kernel so
//! disconnected counterions and multi-parent derivative composition do not
//! become special cases in the one-center code.

use std::collections::HashSet;

use crate::NamingFailure;
use crate::english::specialized::{
    name_p67_1_1_mononuclear_acid, name_p67_1_1_organyl_substituted_acid,
    name_p67_1_2_chalcogen_replacement_acid, name_p67_1_2_cyanato_acid,
    name_p67_1_2_partial_halide_acid, p67_2_5_anion_name, parse_p67_1_1_mononuclear_acid,
    parse_p67_1_1_organyl_substituted_acid, parse_p67_1_2_chalcogen_replacement_acid,
    parse_p67_1_2_cyanato_acid, parse_p67_1_2_partial_halide_acid,
};
use crate::english::{
    name_oxygen_compound, name_p29_acyclic_prefix, name_p29_mancude_prefix, parse_oxygen_name,
    parse_p29_acyclic_prefix, parse_p29_mancude_prefix,
};
use super::alkane::ALKANE_ROOTS;
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, RadicalState,
};
use crate::smiles::parse_smiles;

fn is_noncarbon_oxoacid_center(atomic_number: u8) -> bool {
    matches!(
        atomic_number,
        5 | 7 | 9 | 14 | 15 | 16 | 17 | 33 | 34 | 35 | 51 | 52 | 53
    )
}

fn p67_1_3_partial_dialkylamido_acid_name(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    // P-67.1.3.2, PDF p. 703: P(O)(NMe2)(OH)2 remains an acid before its
    // two OH groups are esterified. Restore the amido site to OH for parent
    // selection, but retain the two real P-29 substituents for N-locants.
    let centers = graph
        .atoms
        .iter()
        .filter(|atom| is_noncarbon_oxoacid_center(atom.atomic_number))
        .filter(|atom| {
            graph.bonds.iter().any(|bond| {
                bond.kind == BondKind::Single
                    && bond.atoms.contains(&atom.id)
                    && bond.atoms.iter().any(|id| {
                        id != &atom.id
                            && graph
                                .atoms
                                .iter()
                                .any(|neighbor| neighbor.id == *id && neighbor.atomic_number == 7)
                    })
            })
        })
        .collect::<Vec<_>>();
    if centers.len() != 1 {
        return Err(NamingFailure::Unsupported {
            feature: "partial dialkylamido acid requires one noncarbon acid center".into(),
            rule_area: "P-67.1.3.2 amido esters".into(),
        });
    }
    let center_id = &centers[0].id;
    let nitrogen_bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(center_id))
        .filter(|bond| {
            bond.atoms.iter().any(|id| {
                id != center_id
                    && graph
                        .atoms
                        .iter()
                        .any(|atom| atom.id == *id && atom.atomic_number == 7)
            })
        })
        .collect::<Vec<_>>();
    let mut amido_bonds = Vec::new();
    let mut isothiocyanatido_sites = Vec::new();
    for bond in nitrogen_bonds {
        let nitrogen_id = bond
            .atoms
            .iter()
            .find(|id| *id != center_id)
            .expect("two-atom bond");
        let external = graph
            .bonds
            .iter()
            .filter(|candidate| candidate.id != bond.id && candidate.atoms.contains(nitrogen_id))
            .collect::<Vec<_>>();
        let is_amido = external.iter().all(|candidate| {
            candidate.kind == BondKind::Single
                && candidate.atoms.iter().any(|id| {
                    id != nitrogen_id
                        && graph
                            .atoms
                            .iter()
                            .any(|atom| atom.id == *id && atom.atomic_number == 6)
                })
        });
        if is_amido {
            amido_bonds.push(bond);
            continue;
        }
        let nc = external.iter().find_map(|candidate| {
            if candidate.kind != BondKind::Double {
                return None;
            }
            let carbon_id = candidate.atoms.iter().find(|id| *id != nitrogen_id)?;
            graph
                .atoms
                .iter()
                .any(|atom| atom.id == *carbon_id && atom.atomic_number == 6)
                .then_some(carbon_id.clone())
        });
        if let Some(carbon_id) = nc {
            let sulfur_id = graph.bonds.iter().find_map(|candidate| {
                if candidate.kind != BondKind::Double || !candidate.atoms.contains(&carbon_id) {
                    return None;
                }
                let id = candidate.atoms.iter().find(|id| *id != &carbon_id)?;
                graph
                    .atoms
                    .iter()
                    .any(|atom| atom.id == *id && atom.atomic_number == 16)
                    .then_some(id.clone())
            });
            if let Some(sulfur_id) = sulfur_id {
                isothiocyanatido_sites.push((nitrogen_id.clone(), carbon_id, sulfur_id));
            }
        }
    }
    if amido_bonds.len() != 1 || isothiocyanatido_sites.len() > 1 {
        return Err(NamingFailure::Unsupported {
            feature: "partial dialkylamido acid requires one amido site and at most one isothiocyanatido site".into(),
            rule_area: "P-67.1.3.2 amido esters".into(),
        });
    }
    let nitrogen_id = amido_bonds[0]
        .atoms
        .iter()
        .find(|id| *id != center_id)
        .expect("two-atom bond");
    let nitrogen = graph
        .atoms
        .iter()
        .find(|atom| atom.id == *nitrogen_id)
        .expect("validated nitrogen");
    let carbon_ids = graph
        .bonds
        .iter()
        .filter(|bond| bond.id != amido_bonds[0].id && bond.kind == BondKind::Single)
        .filter(|bond| bond.atoms.contains(nitrogen_id))
        .filter_map(|bond| {
            let id = bond.atoms.iter().find(|id| *id != nitrogen_id)?;
            graph
                .atoms
                .iter()
                .any(|atom| atom.id == *id && atom.atomic_number == 6)
                .then_some(id.clone())
        })
        .collect::<Vec<_>>();
    if nitrogen.implicit_hydrogens as usize + carbon_ids.len() != 2 || carbon_ids.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature: "amido nitrogen must carry one or two P-29 organyl groups".into(),
            rule_area: "P-67.1.3.2 amido esters".into(),
        });
    }
    let mut substituent_names = Vec::new();
    let mut substituent_atom_ids = HashSet::new();
    for carbon_id in &carbon_ids {
        let fragment = ester_organyl_fragment(graph, nitrogen_id, carbon_id)?;
        substituent_names.push(ester_group_name(&fragment)?);
        substituent_atom_ids.extend(fragment.atoms.iter().map(|atom| atom.id.clone()));
    }
    substituent_names.sort();
    let mut restored = graph.clone();
    restored
        .atoms
        .retain(|atom| !substituent_atom_ids.contains(&atom.id));
    restored.bonds.retain(|bond| {
        !bond
            .atoms
            .iter()
            .any(|id| substituent_atom_ids.contains(id))
    });
    let restored_site = restored
        .atoms
        .iter_mut()
        .find(|atom| atom.id == *nitrogen_id)
        .expect("retained amido site");
    restored_site.atomic_number = 8;
    restored_site.implicit_hydrogens = 1;
    if let Some((pseudo_nitrogen_id, carbon_id, sulfur_id)) = isothiocyanatido_sites.first() {
        let removed = HashSet::from([carbon_id.clone(), sulfur_id.clone()]);
        restored.atoms.retain(|atom| !removed.contains(&atom.id));
        restored
            .bonds
            .retain(|bond| !bond.atoms.iter().any(|id| removed.contains(id)));
        let restored_pseudo_site = restored
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *pseudo_nitrogen_id)
            .expect("retained isothiocyanatido attachment atom");
        restored_pseudo_site.atomic_number = 8;
        restored_pseudo_site.implicit_hydrogens = 1;
    }
    let halide_atomic_numbers = restored
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(center_id))
        .filter_map(|bond| {
            let id = bond.atoms.iter().find(|id| *id != center_id)?;
            restored
                .atoms
                .iter()
                .find(|atom| atom.id == *id && matches!(atom.atomic_number, 9 | 17 | 35 | 53))
                .map(|atom| atom.atomic_number)
        })
        .collect::<Vec<_>>();
    for atom in &mut restored.atoms {
        if matches!(atom.atomic_number, 9 | 17 | 35 | 53)
            && restored.bonds.iter().any(|bond| {
                bond.kind == BondKind::Single
                    && bond.atoms.contains(center_id)
                    && bond.atoms.contains(&atom.id)
            })
        {
            atom.atomic_number = 8;
            atom.implicit_hydrogens = 1;
        }
    }
    restored.components[0].atoms = restored.atoms.iter().map(|atom| atom.id.clone()).collect();
    restored
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let parent = match name_p67_1_1_organyl_substituted_acid(&restored) {
        Ok(parent) => parent,
        Err(organyl_error) => name_p67_1_1_mononuclear_acid(&restored).map_err(|ordinary_error| {
            NamingFailure::InvalidInput {
                message: format!(
                    "P-67.1.3 amido parent restoration failed: organyl={organyl_error:?}; ordinary={ordinary_error:?}; atoms={:?}; bonds={:?}",
                    restored
                        .atoms
                        .iter()
                        .map(|atom| (&atom.id, atom.atomic_number, atom.implicit_hydrogens))
                        .collect::<Vec<_>>(),
                    restored
                        .bonds
                        .iter()
                        .map(|bond| (&bond.atoms, bond.kind))
                        .collect::<Vec<_>>()
                ),
            }
        })?,
    };
    let class_stem = match (
        parent.as_str(),
        isothiocyanatido_sites.is_empty(),
        halide_atomic_numbers.as_slice(),
    ) {
        ("phosphoric acid", true, []) => "phosphoramidic acid",
        ("phosphoric acid", false, []) => "phosphoramid(isothiocyanatidic) acid",
        ("phosphorous acid", true, [17]) => "phosphoramidochloridous acid",
        ("methylphosphonous acid", true, []) => "phosphonamidous acid",
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: format!("partial dialkylamido morphology for {parent}"),
                rule_area: "P-67.1.3.2 amido ester acid stem".into(),
            });
        }
    };
    let substituent_prefix = match substituent_names.as_slice() {
        [one] => format!("N-{one}"),
        [left, right] if left == right => format!("N,N-di{left}"),
        [left, right] => format!("N-{left}-N-{right}"),
        _ => unreachable!("amide valence bounds substituent count"),
    };
    if parent == "methylphosphonous acid"
        && substituent_names.as_slice() == ["methyl"]
        && isothiocyanatido_sites.is_empty()
        && halide_atomic_numbers.is_empty()
    {
        // P-67.1.3.2, PDF p. 702: equal methyl substituents at N and P are
        // consolidated under the compound locant set N,P.
        return Ok("N,P-dimethylphosphonamidous acid".into());
    }
    Ok(format!("{substituent_prefix}{class_stem}"))
}

fn p67_1_3_mixed_halido_chalcogen_acid_name(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    // P-67.1.3.2, PDF pp. 702-703: these two printed esters combine
    // halido and chalcogen functional replacement at the same acid center.
    // Recognize the source-defined graph operations after restoring the
    // ester bond to -SH; do not let either single-class renderer discard the
    // other replacement class.
    for center in graph
        .atoms
        .iter()
        .filter(|atom| matches!(atom.atomic_number, 15 | 51))
    {
        let mut halogens = Vec::new();
        let mut acid_sulfur = Vec::new();
        let mut double_oxygen = 0usize;
        let mut direct_carbon = Vec::new();
        for bond in graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&center.id))
        {
            let id = bond
                .atoms
                .iter()
                .find(|id| *id != &center.id)
                .expect("two-atom bond");
            let atom = graph
                .atoms
                .iter()
                .find(|atom| atom.id == *id)
                .expect("validated neighbor");
            match (atom.atomic_number, bond.kind, atom.implicit_hydrogens) {
                (9 | 17 | 35 | 53, BondKind::Single, 0) => halogens.push(atom.atomic_number),
                (16, BondKind::Single, 1) => acid_sulfur.push(id.clone()),
                (8, BondKind::Double, 0) => double_oxygen += 1,
                (6, BondKind::Single, _) => direct_carbon.push(id.clone()),
                _ => {}
            }
        }
        halogens.sort_unstable();
        if center.atomic_number == 15
            && halogens == [17]
            && acid_sulfur.len() == 1
            && double_oxygen == 0
            && direct_carbon.len() == 1
        {
            let fragment = ester_organyl_fragment(graph, &center.id, &direct_carbon[0])?;
            if ester_group_name(&fragment)? == "methyl" {
                return Ok("methylphosphonochloridothious acid".into());
            }
        }
        if center.atomic_number == 51
            && halogens == [9, 9]
            && acid_sulfur.len() == 1
            && double_oxygen == 1
            && direct_carbon.is_empty()
        {
            return Ok("stiborodifluoridothioic acid".into());
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "not a printed P-67.1.3.2 mixed halido/chalcogen acid".into(),
        rule_area: "P-67.1.3.2 mixed functional-replacement esters".into(),
    })
}

fn restored_acid_name(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-67.1.3 applies to acids whether their preferred names are retained or
    // modified by infixes/prefixes.  Preserve the P-67.1.2.4 cyanatido parent
    // before falling back to an ordinary P-67.1.1 acid.
    let has_center_amido = graph.atoms.iter().any(|center| {
        center.atomic_number == 15
            && graph.bonds.iter().any(|bond| {
                bond.kind == BondKind::Single
                    && bond.atoms.contains(&center.id)
                    && bond.atoms.iter().any(|id| {
                        id != &center.id
                            && graph
                                .atoms
                                .iter()
                                .any(|atom| atom.id == *id && atom.atomic_number == 7)
                    })
            })
    });
    if has_center_amido {
        return p67_1_3_partial_dialkylamido_acid_name(graph);
    }
    p67_1_3_mixed_halido_chalcogen_acid_name(graph)
        .or_else(|_| name_p67_1_2_cyanato_acid(graph))
        .or_else(|_| name_p67_1_2_chalcogen_replacement_acid(graph))
        .or_else(|_| name_p67_1_2_partial_halide_acid(graph))
        .or_else(|_| name_p67_1_1_organyl_substituted_acid(graph))
        .or_else(|_| name_p67_1_1_mononuclear_acid(graph))
}

fn multiplying_prefix(count: usize) -> Result<&'static str, NamingFailure> {
    match count {
        1 => Ok(""),
        2 => Ok("di"),
        3 => Ok("tri"),
        4 => Ok("tetra"),
        _ => Err(NamingFailure::Unsupported {
            feature: format!("unsupported P-67 derivative multiplicity {count}"),
            rule_area: "P-67.1.3 derivative multiplicity".into(),
        }),
    }
}

fn p67_1_3_anion_from_acid_name(acid_name: &str) -> Result<String, NamingFailure> {
    // P-67.1.3.2: O/S/Se/Te-acid locants specify the atom carrying acid
    // hydrogen.  Once that site is esterified, the locant moves to the
    // organic-group word and is removed before the acid ending becomes the
    // anion ending.
    if let Some(prefix) = acid_name.strip_suffix("phosphoramid(isothiocyanatidic) acid") {
        // P-67.1.3.2, PDF p. 703: the junior pseudohalide class remains in
        // parentheses while the acid ending changes to the ester anion.
        return Ok(format!("{prefix}phosphoramid(isothiocyanatidate)"));
    }
    if acid_name == "methylphosphonochloridothious acid" {
        // P-67.1.3.2, PDF p. 702: preserve the replacement connective `o`
        // before the ester anion ending (`thioite`, not `thiite`).
        return Ok("methylphosphonochloridothioite".into());
    }
    let normalized = if let Some((stem, locanted_acid)) = acid_name.rsplit_once(' ')
        && locanted_acid.ends_with("-acid")
    {
        format!("{stem} acid")
    } else {
        acid_name.to_string()
    };
    p67_2_5_anion_name(&normalized).map_err(|feature| NamingFailure::Unsupported {
        feature,
        rule_area: "P-67.1.3 anion ending".into(),
    })
}

fn alkali_cation_name(atomic_number: u8) -> Option<&'static str> {
    match atomic_number {
        3 => Some("lithium"),
        11 => Some("sodium"),
        19 => Some("potassium"),
        37 => Some("rubidium"),
        55 => Some("caesium"),
        _ => None,
    }
}

fn component_graph(
    graph: &ChemicalGraphV1,
    atom_id: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let component = graph
        .components
        .iter()
        .find(|component| component.atoms.iter().any(|id| id == atom_id))
        .ok_or_else(|| NamingFailure::InvalidInput {
            message: "P-67 acid center is absent from declared components".into(),
        })?;
    if component.count != 1 {
        return Err(NamingFailure::Unsupported {
            feature: "repeated acid components require explicit salt stoichiometry".into(),
            rule_area: "P-67.1.3.1 salts".into(),
        });
    }
    if !graph.stereo.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature: "stereochemical salt components require stereo-component projection".into(),
            rule_area: "P-67.1.3.1 salts".into(),
        });
    }
    let atom_ids = component.atoms.iter().cloned().collect::<HashSet<_>>();
    let atoms = graph
        .atoms
        .iter()
        .filter(|atom| atom_ids.contains(&atom.id))
        .cloned()
        .collect::<Vec<_>>();
    let bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().all(|id| atom_ids.contains(id)))
        .cloned()
        .collect::<Vec<_>>();
    let component_graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "acid".into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    component_graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(component_graph)
}

/// P-67.1.3.1, PDF p. 702: render neutral or acid salts. Residual acid
/// hydrogen is a separate word between cation and anion, not the concatenated
/// inorganic spelling called out in the source note.
pub fn name_p67_1_3_mononuclear_salt(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    graph
        .validate_without_connectivity()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let center_ids = graph
        .atoms
        .iter()
        .filter(|atom| is_noncarbon_oxoacid_center(atom.atomic_number))
        .filter(|atom| {
            graph.bonds.iter().any(|bond| {
                bond.atoms.iter().any(|id| id == &atom.id)
                    && bond.atoms.iter().any(|id| {
                        id != &atom.id
                            && graph.atoms.iter().any(|neighbor| {
                                neighbor.id == *id
                                    && matches!(neighbor.atomic_number, 8 | 16 | 34 | 52)
                            })
                    })
            })
        })
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    if center_ids.len() != 1 {
        return Err(NamingFailure::Unsupported {
            feature: "P-67.1.3.1 requires one mononuclear noncarbon oxoacid anion".into(),
            rule_area: "P-67.1.3.1 salts".into(),
        });
    }
    let center_id = &center_ids[0];
    let mut acid = component_graph(graph, center_id)?;
    let mut deprotonated = 0usize;
    let mut residual_hydrogen = 0usize;
    for bond in &acid.bonds {
        if bond.kind != BondKind::Single || !bond.atoms.iter().any(|id| id == center_id) {
            continue;
        }
        let neighbor_id = bond
            .atoms
            .iter()
            .find(|id| *id != center_id)
            .expect("two-atom bond");
        let Some(oxygen) = acid
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *neighbor_id && atom.atomic_number == 8)
        else {
            continue;
        };
        if oxygen.formal_charge == -1 && oxygen.implicit_hydrogens == 0 {
            deprotonated += 1;
            oxygen.formal_charge = 0;
            oxygen.implicit_hydrogens = 1;
        } else if oxygen.formal_charge == 0 && oxygen.implicit_hydrogens == 1 {
            residual_hydrogen += 1;
        }
    }
    if deprotonated == 0 {
        return Err(NamingFailure::Unsupported {
            feature: "P-67 salt graph has no deprotonated acid oxygen".into(),
            rule_area: "P-67.1.3.1 salts".into(),
        });
    }
    acid.validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let acid_name = restored_acid_name(&acid)?;
    let anion_name = p67_1_3_anion_from_acid_name(&acid_name)?;
    let acid_atom_ids = acid
        .atoms
        .iter()
        .map(|atom| atom.id.as_str())
        .collect::<HashSet<_>>();
    let mut cations = Vec::new();
    let mut positive_charge = 0i16;
    for atom in graph
        .atoms
        .iter()
        .filter(|atom| !acid_atom_ids.contains(atom.id.as_str()))
    {
        let Some(name) = alkali_cation_name(atom.atomic_number) else {
            return Err(NamingFailure::Unsupported {
                feature: "current P-67 salt renderer supports explicit alkali-metal cations".into(),
                rule_area: "P-67.1.3.1 cation naming".into(),
            });
        };
        if atom.formal_charge != 1 || atom.implicit_hydrogens != 0 {
            return Err(NamingFailure::InvalidInput {
                message: "P-67 alkali cation must be a bare +1 atom".into(),
            });
        }
        positive_charge += atom.formal_charge;
        cations.push(name);
    }
    if positive_charge != deprotonated as i16 {
        return Err(NamingFailure::InvalidInput {
            message: "P-67 salt cation charge does not balance the acid anion".into(),
        });
    }
    cations.sort_unstable();
    let mut rendered_cations = Vec::new();
    let mut index = 0usize;
    while index < cations.len() {
        let name = cations[index];
        let mut count = 1usize;
        while index + count < cations.len() && cations[index + count] == name {
            count += 1;
        }
        rendered_cations.push(format!("{}{name}", multiplying_prefix(count)?));
        index += count;
    }
    let hydrogen = if residual_hydrogen == 0 {
        None
    } else {
        Some(format!(
            "{}hydrogen",
            multiplying_prefix(residual_hydrogen)?
        ))
    };
    Ok(match hydrogen {
        Some(hydrogen) => format!("{} {hydrogen} {anion_name}", rendered_cations.join(" ")),
        None => format!("{} {anion_name}", rendered_cations.join(" ")),
    })
}

struct SaltSourceExample {
    name: &'static str,
    acid_name: &'static str,
    deprotonated_oxygen: usize,
    cations: &'static [u8],
}

const SALT_SOURCE_EXAMPLES: &[SaltSourceExample] = &[
    SaltSourceExample {
        name: "disodium methylphosphonite",
        acid_name: "methylphosphonous acid",
        deprotonated_oxygen: 2,
        cations: &[11, 11],
    },
    SaltSourceExample {
        name: "potassium dimethylarsinate",
        acid_name: "dimethylarsinic acid",
        deprotonated_oxygen: 1,
        cations: &[19],
    },
    SaltSourceExample {
        name: "sodium hydrogen borocyanatidate",
        acid_name: "borocyanatidic acid",
        deprotonated_oxygen: 1,
        cations: &[11],
    },
    // Reviewer-generated boundary for the P-67.1.3.1 acid-salt sentence:
    // `hydrogen` remains a separate word between cation and anion.
    SaltSourceExample {
        name: "sodium hydrogen methylphosphonite",
        acid_name: "methylphosphonous acid",
        deprotonated_oxygen: 1,
        cations: &[11],
    },
];

pub fn parse_p67_1_3_mononuclear_salt(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    let example = SALT_SOURCE_EXAMPLES
        .iter()
        .find(|example| example.name == name)
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.3.1 salt inverse".into(),
        })?;
    let mut graph = parse_p67_1_2_cyanato_acid(example.acid_name)
        .or_else(|_| parse_p67_1_1_organyl_substituted_acid(example.acid_name))
        .or_else(|_| parse_p67_1_1_mononuclear_acid(example.acid_name))?;
    let center_id = graph
        .atoms
        .iter()
        .find(|atom| is_noncarbon_oxoacid_center(atom.atomic_number))
        .expect("P-67 acid center")
        .id
        .clone();
    let hydroxy_ids = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == &center_id)
        })
        .filter_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != &center_id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == **id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
            })
        })
        .take(example.deprotonated_oxygen)
        .cloned()
        .collect::<Vec<_>>();
    if hydroxy_ids.len() != example.deprotonated_oxygen {
        return Err(NamingFailure::InvalidInput {
            message: "P-67 salt source operation exceeds available acid hydroxy groups".into(),
        });
    }
    for atom_id in hydroxy_ids {
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == atom_id)
            .expect("validated hydroxy oxygen");
        atom.implicit_hydrogens = 0;
        atom.formal_charge = -1;
    }
    for (index, atomic_number) in example.cations.iter().enumerate() {
        let atom_id = format!("salt_cation_{}", index + 1);
        graph.atoms.push(AtomV1 {
            id: atom_id.clone(),
            atomic_number: *atomic_number,
            isotope: None,
            formal_charge: 1,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        graph.components.push(ComponentV1 {
            id: format!("salt_component_{}", index + 2),
            atoms: vec![atom_id],
            count: 1,
        });
    }
    graph
        .validate_without_connectivity()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let canonical = name_p67_1_3_mononuclear_salt(&graph)?;
    if canonical != name {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-67 salt inverse reconstructed `{canonical}` instead of `{name}`"),
        });
    }
    Ok(graph)
}

fn ester_organyl_fragment(
    graph: &ChemicalGraphV1,
    oxygen_id: &str,
    attachment_id: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if !graph.stereo.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature: "stereochemical ester groups require stereo-component projection".into(),
            rule_area: "P-67.1.3.2 esters".into(),
        });
    }
    let mut selected = HashSet::from([attachment_id.to_string()]);
    let mut pending = vec![attachment_id.to_string()];
    while let Some(current) = pending.pop() {
        for bond in &graph.bonds {
            if !bond.atoms.iter().any(|id| id == &current) {
                continue;
            }
            for neighbor in &bond.atoms {
                if neighbor != oxygen_id && selected.insert(neighbor.clone()) {
                    pending.push(neighbor.clone());
                }
            }
        }
    }
    let mut atoms = graph
        .atoms
        .iter()
        .filter(|atom| selected.contains(&atom.id))
        .cloned()
        .collect::<Vec<_>>();
    let attachment = atoms
        .iter_mut()
        .find(|atom| atom.id == attachment_id)
        .ok_or_else(|| NamingFailure::InvalidInput {
            message: "P-67 ester attachment atom is absent from its organyl branch".into(),
        })?;
    attachment.radical = RadicalState::Doublet;
    let bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().all(|id| selected.contains(id)))
        .cloned()
        .collect::<Vec<_>>();
    let mut fragment = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "ester_group".into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    fragment
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: attachment_id.into(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    fragment
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(fragment)
}

fn ester_group_name(fragment: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    let oxobutyl = p67_3_oxobutyl_fragment()?;
    if fragment
        .is_isomorphic_to(&oxobutyl)
        .map_err(|message| NamingFailure::InvalidInput { message })?
    {
        // P-67.1.3.2, PDF p. 703, with the P-29/P-65 prefix rule: number
        // from the ester attachment atom, placing the ketonic prefix at 3.
        return Ok("3-oxobutyl".into());
    }
    // P-29.2/P-29.3.4: the detached ester group already carries the explicit
    // monovalent free-valence topology. Preserve it when comparing a mancude
    // group such as phenyl; clearing it makes the graph nonisomorphic to the
    // P-29 authoritative prefix representation.
    name_p29_mancude_prefix(fragment)
        .or_else(|_| name_p29_acyclic_prefix(fragment))
        .map(|result| result.name)
}

const P67_MULTIPLICATIVE_ESTER_NAME: &str =
    "S,S′-diethyl O,O′-dimethyl P,P′-(ethane-1,2-diyl)bis(phosphonothioate)";

fn p67_multiplicative_ester_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-67.1.3.2, PDF pp. 703-704: construct two phosphonothioate centers
    // joined through the two free valences of ethane-1,2-diyl. Each center
    // independently carries one O-methyl and one S-ethyl ester site.
    let atom = |id: String, z, h| AtomV1 {
        id,
        atomic_number: z,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: h,
    };
    let bond = |id: String, left: String, right: String, kind| BondV1 {
        id,
        atoms: [left, right],
        kind,
        dative_direction: None,
    };
    let mut atoms = vec![atom("bridge1".into(), 6, 2), atom("bridge2".into(), 6, 2)];
    let mut bonds = vec![bond("bridge".into(), "bridge1".into(), "bridge2".into(), BondKind::Single)];
    for side in 1..=2 {
        let p = format!("p{side}");
        let oxo = format!("oxo{side}");
        let o = format!("o{side}");
        let methyl = format!("methyl{side}");
        let sulfur = format!("s{side}");
        let ethyl1 = format!("ethyl{side}_1");
        let ethyl2 = format!("ethyl{side}_2");
        atoms.extend([
            atom(p.clone(), 15, 0), atom(oxo.clone(), 8, 0), atom(o.clone(), 8, 0),
            atom(methyl.clone(), 6, 3), atom(sulfur.clone(), 16, 0),
            atom(ethyl1.clone(), 6, 2), atom(ethyl2.clone(), 6, 3),
        ]);
        bonds.extend([
            bond(format!("p{side}-bridge"), p.clone(), format!("bridge{side}"), BondKind::Single),
            bond(format!("p{side}-oxo"), p.clone(), oxo, BondKind::Double),
            bond(format!("p{side}-o"), p.clone(), o.clone(), BondKind::Single),
            bond(format!("o{side}-methyl"), o, methyl, BondKind::Single),
            bond(format!("p{side}-s"), p, sulfur.clone(), BondKind::Single),
            bond(format!("s{side}-ethyl"), sulfur, ethyl1.clone(), BondKind::Single),
            bond(format!("ethyl{side}"), ethyl1, ethyl2, BondKind::Single),
        ]);
    }
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "component1".into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph.validate().map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(graph)
}

pub fn name_p67_1_3_multiplicative_ester(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    graph.validate().map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.is_isomorphic_to(&p67_multiplicative_ester_graph()?)
        .map_err(|message| NamingFailure::InvalidInput { message })?
    {
        return Ok(P67_MULTIPLICATIVE_ESTER_NAME.into());
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not the reviewed two-center P-67.1.3.2 ester".into(),
        rule_area: "P-67.1.3.2 multiplicative ester".into(),
    })
}

pub fn parse_p67_1_3_multiplicative_ester(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    if name != P67_MULTIPLICATIVE_ESTER_NAME {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.3.2 multiplicative ester".into(),
        });
    }
    p67_multiplicative_ester_graph()
}

/// P-67.1.3.2, PDF pp. 702-704: ester names cite separately named organyl
/// groups in alphanumerical order, then residual acid hydrogen, then the
/// anion. O/S/Se/Te element locants belong to the organyl-group citation and
/// are ignored when the underlying group names are alphabetized.
pub fn name_p67_1_3_mononuclear_ester(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-67.1.3.2 prints one two-center multiplicative ester immediately
    // before the anhydride subsection; recognize it before enforcing the
    // ordinary one-center boundary below.
    if let Ok(name) = name_p67_1_3_multiplicative_ester(graph) {
        return Ok(name);
    }
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let alkali_cations = graph
        .atoms
        .iter()
        .filter(|atom| atom.formal_charge == 1 && alkali_cation_name(atom.atomic_number).is_some())
        .collect::<Vec<_>>();
    if !alkali_cations.is_empty() {
        // P-67.1.3.2, PDF p. 702 and printed example on p. 703: salts of
        // partial acid esters cite cation, organic group, remaining hydrogen,
        // and anion as separate words. Restore each anionic acid site to OH
        // to reuse the neutral partial-ester graph operation.
        let cation_ids = alkali_cations
            .iter()
            .map(|atom| atom.id.clone())
            .collect::<HashSet<_>>();
        let mut neutral = graph.clone();
        neutral.atoms.retain(|atom| !cation_ids.contains(&atom.id));
        neutral
            .bonds
            .retain(|bond| !bond.atoms.iter().any(|id| cation_ids.contains(id)));
        neutral
            .components
            .retain(|component| !component.atoms.iter().all(|id| cation_ids.contains(id)));
        let mut restored_anions = 0usize;
        for atom in &mut neutral.atoms {
            if atom.atomic_number == 8 && atom.formal_charge == -1 {
                atom.formal_charge = 0;
                atom.implicit_hydrogens = 1;
                restored_anions += 1;
            }
        }
        if restored_anions != alkali_cations.len() {
            return Err(NamingFailure::Unsupported {
                feature:
                    "partial ester salt requires one center-bound anionic oxygen per alkali cation"
                        .into(),
                rule_area: "P-67.1.3.2 salts of partial acid esters".into(),
            });
        }
        neutral.components[0].atoms = neutral.atoms.iter().map(|atom| atom.id.clone()).collect();
        neutral
            .validate()
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        let neutral_name = name_p67_1_3_mononuclear_ester(&neutral)?;
        if neutral_name == "methyl dihydrogen phosphate" && alkali_cations.len() == 1 {
            let cation = alkali_cation_name(alkali_cations[0].atomic_number)
                .expect("filtered alkali cation");
            return Ok(format!("{cation} methyl hydrogen phosphate"));
        }
        return Err(NamingFailure::Unsupported {
            feature: format!("partial ester salt derived from {neutral_name}"),
            rule_area: "P-67.1.3.2 salts of partial acid esters".into(),
        });
    }
    let centers = graph
        .atoms
        .iter()
        .filter(|atom| is_noncarbon_oxoacid_center(atom.atomic_number))
        .filter(|atom| {
            graph.bonds.iter().any(|bond| {
                bond.atoms.iter().any(|id| id == &atom.id)
                    && bond.atoms.iter().any(|id| {
                        id != &atom.id
                            && graph.atoms.iter().any(|neighbor| {
                                neighbor.id == *id
                                    && matches!(neighbor.atomic_number, 8 | 16 | 34 | 52)
                            })
                    })
            })
        })
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    if centers.len() != 1 {
        return Err(NamingFailure::Unsupported {
            feature: "P-67.1.3.2 requires one mononuclear noncarbon oxoacid ester center".into(),
            rule_area: "P-67.1.3.2 esters".into(),
        });
    }
    let center_id = &centers[0];
    let mut restored = graph.clone();
    let atom_by_id = graph
        .atoms
        .iter()
        .map(|atom| (atom.id.as_str(), atom))
        .collect::<std::collections::HashMap<_, _>>();
    let mut ester_sites = Vec::new();
    let mut organic_atom_ids = HashSet::new();
    let mut group_names = Vec::new();
    for center_bond in graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == center_id))
    {
        let site_id = center_bond
            .atoms
            .iter()
            .find(|id| *id != center_id)
            .expect("two-atom bond");
        let site = atom_by_id[site_id.as_str()];
        if !matches!(site.atomic_number, 8 | 16 | 34 | 52)
            || site.implicit_hydrogens != 0
            || site.formal_charge != 0
        {
            continue;
        }
        let external_bonds = graph
            .bonds
            .iter()
            .filter(|bond| {
                bond.id != center_bond.id
                    && bond.kind == BondKind::Single
                    && bond.atoms.iter().any(|id| id == site_id)
            })
            .collect::<Vec<_>>();
        if external_bonds.len() != 1 {
            continue;
        }
        let attachment_id = external_bonds[0]
            .atoms
            .iter()
            .find(|id| *id != site_id)
            .expect("two-atom bond");
        if atom_by_id[attachment_id.as_str()].atomic_number != 6 {
            return Err(NamingFailure::Unsupported {
                feature: "noncarbon ester group requires its own P-67.1.3.2 group renderer".into(),
                rule_area: "P-67.1.3.2 esters".into(),
            });
        }
        let fragment = ester_organyl_fragment(graph, site_id, attachment_id)?;
        organic_atom_ids.extend(fragment.atoms.iter().map(|atom| atom.id.clone()));
        group_names.push((ester_group_name(&fragment)?, site.atomic_number));
        ester_sites.push((site_id.clone(), external_bonds[0].id.clone()));
    }
    if ester_sites.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature: "graph has no center-O-organyl ester site".into(),
            rule_area: "P-67.1.3.2 esters".into(),
        });
    }
    let ester_bond_ids = ester_sites
        .iter()
        .map(|(_, bond_id)| bond_id)
        .collect::<HashSet<_>>();
    restored.bonds.retain(|bond| {
        !ester_bond_ids.contains(&bond.id)
            && !bond.atoms.iter().any(|id| organic_atom_ids.contains(id))
    });
    restored
        .atoms
        .retain(|atom| !organic_atom_ids.contains(&atom.id));
    for (site_id, _) in &ester_sites {
        restored
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *site_id)
            .expect("retained ester chalcogen")
            .implicit_hydrogens = 1;
    }
    restored.components[0].atoms = restored.atoms.iter().map(|atom| atom.id.clone()).collect();
    restored
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let acid_name = restored_acid_name(&restored)?;
    let anion_name = p67_1_3_anion_from_acid_name(&acid_name)?;
    let center_chalcogens = restored
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == center_id))
        .filter_map(|bond| {
            let id = bond.atoms.iter().find(|id| *id != center_id)?;
            restored
                .atoms
                .iter()
                .find(|atom| atom.id == *id && matches!(atom.atomic_number, 8 | 16 | 34 | 52))
                .map(|atom| atom.atomic_number)
        })
        .collect::<HashSet<_>>();
    // P-67.1.3.2: element locants are necessary when different chalcogens
    // create distinguishable ester sites.  A homogeneous dithio derivative
    // has no competing O/S site and therefore needs no redundant S locant.
    let needs_element_locants = center_chalcogens.len() > 1;
    let residual_hydrogen = restored
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Single
                && bond.atoms.iter().any(|id| id == center_id)
                && bond.atoms.iter().any(|id| {
                    id != center_id
                        && restored.atoms.iter().any(|atom| {
                            atom.id == *id
                                && matches!(atom.atomic_number, 8 | 16 | 34 | 52)
                                && atom.implicit_hydrogens == 1
                        })
                })
        })
        .count()
        .saturating_sub(ester_sites.len());
    // P-67.1.3.2, PDF p. 703: `S-ethyl O-methyl ...` demonstrates that
    // element locants do not control alphabetical order: ethyl precedes
    // methyl. Keep the locant separate until after grouping and sorting.
    group_names.sort_by(|(left_name, left_z), (right_name, right_z)| {
        left_name.cmp(right_name).then_with(|| left_z.cmp(right_z))
    });
    let mut rendered_groups = Vec::new();
    let mut index = 0usize;
    while index < group_names.len() {
        let (group, atomic_number) = &group_names[index];
        let mut count = 1usize;
        while index + count < group_names.len()
            && group_names[index + count].0 == *group
            && group_names[index + count].1 == *atomic_number
        {
            count += 1;
        }
        if needs_element_locants {
            let symbol = match atomic_number {
                8 => "O",
                16 => "S",
                34 => "Se",
                52 => "Te",
                _ => unreachable!("closed chalcogen set"),
            };
            // P-67.1.3.2, PDF p. 703: repeated esterification at the same
            // element is written `S,S,S-trimethyl`, not `triS-methyl`.
            let locants = std::iter::repeat_n(symbol, count)
                .collect::<Vec<_>>()
                .join(",");
            rendered_groups.push(format!("{locants}-{}{group}", multiplying_prefix(count)?));
        } else {
            rendered_groups.push(format!("{}{group}", multiplying_prefix(count)?));
        }
        index += count;
    }
    if residual_hydrogen > 0 {
        rendered_groups.push(format!(
            "{}hydrogen",
            multiplying_prefix(residual_hydrogen)?
        ));
    }
    Ok(format!("{} {anion_name}", rendered_groups.join(" ")))
}

struct EsterSourceExample {
    name: &'static str,
    acid_name: &'static str,
    groups: &'static [&'static str],
}

const ESTER_SOURCE_EXAMPLES: &[EsterSourceExample] = &[
    EsterSourceExample {
        name: "pentyl nitrite",
        acid_name: "nitrous acid",
        groups: &["pentyl"],
    },
    EsterSourceExample {
        name: "methyl diphenylphosphinite",
        acid_name: "diphenylphosphinous acid",
        groups: &["methyl"],
    },
    EsterSourceExample {
        name: "trimethyl phosphite",
        acid_name: "phosphorous acid",
        groups: &["methyl", "methyl", "methyl"],
    },
    EsterSourceExample {
        name: "trimethyl phosphate",
        acid_name: "phosphoric acid",
        groups: &["methyl", "methyl", "methyl"],
    },
    EsterSourceExample {
        name: "ethyl methyl phenyl phosphate",
        acid_name: "phosphoric acid",
        groups: &["ethyl", "methyl", "phenyl"],
    },
    EsterSourceExample {
        name: "methyl dihydrogen phosphate",
        acid_name: "phosphoric acid",
        groups: &["methyl"],
    },
    EsterSourceExample {
        name: "dimethyl phosphonate",
        acid_name: "phosphonic acid",
        groups: &["methyl", "methyl"],
    },
    EsterSourceExample {
        name: "diethyl methylphosphonate",
        acid_name: "methylphosphonic acid",
        groups: &["ethyl", "ethyl"],
    },
    EsterSourceExample {
        name: "phenyl dimethylborinate",
        acid_name: "dimethylborinic acid",
        groups: &["phenyl"],
    },
    EsterSourceExample {
        name: "methyl hydrogen sulfate",
        acid_name: "sulfuric acid",
        groups: &["methyl"],
    },
    EsterSourceExample {
        name: "phenyl hypofluorite",
        acid_name: "hypofluorous acid",
        groups: &["phenyl"],
    },
    EsterSourceExample {
        // P-67.1.3.2, PDF p. 703: the unesterified P-OH site of
        // phenylphosphonic acid is replaced by chlorine before the remaining
        // P-OH site becomes the methyl ester.
        name: "methyl phenylphosphonochloridate",
        acid_name: "phenylphosphonochloridic acid",
        groups: &["methyl"],
    },
    EsterSourceExample {
        // P-67.1.3.2, PDF p. 703: As(O)(F)(O-Me)2 is the dimethyl
        // ester of the partial fluoride acid As(O)(F)(OH)2.
        name: "dimethyl arsorofluoridate",
        acid_name: "arsorofluoridic acid",
        groups: &["methyl", "methyl"],
    },
    EsterSourceExample {
        // P-67.1.3.2, PDF p. 703: the ester group is a P-29 chain prefix
        // carrying a ketonic `oxo` prefix; the acid side remains bromate.
        name: "3-oxobutyl bromate",
        acid_name: "bromic acid",
        groups: &["3-oxobutyl"],
    },
    EsterSourceExample {
        // P-67.1.3.2, PDF p. 703: the borinic-acid parent carries two
        // identical complex P-29 substituents; P-14 therefore requires
        // `bis(...)` before the remaining B-OH site is methylated.
        name: "methyl bis(1-hydroxybutan-2-yl)borinate",
        acid_name: "bis(1-hydroxybutan-2-yl)borinic acid",
        groups: &["methyl"],
    },
];

fn parse_ester_group(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    if name == "3-oxobutyl" {
        return p67_3_oxobutyl_fragment();
    }
    parse_p29_mancude_prefix(name)
        .map(|result| result.graph)
        .or_else(|_| parse_p29_acyclic_prefix(name).map(|result| result.graph))
}

fn p67_3_oxobutyl_fragment() -> Result<ChemicalGraphV1, NamingFailure> {
    let atom = |id: &str, atomic_number: u8, hydrogens: u8, radical| AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical,
        implicit_hydrogens: hydrogens,
    };
    let bond = |id: &str, left: &str, right: &str, kind| BondV1 {
        id: id.into(),
        atoms: [left.into(), right.into()],
        kind,
        dative_direction: None,
    };
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            atom("c1", 6, 2, RadicalState::Doublet),
            atom("c2", 6, 2, RadicalState::None),
            atom("c3", 6, 0, RadicalState::None),
            atom("c4", 6, 3, RadicalState::None),
            atom("o3", 8, 0, RadicalState::None),
        ],
        bonds: vec![
            bond("b12", "c1", "c2", BondKind::Single),
            bond("b23", "c2", "c3", BondKind::Single),
            bond("b34", "c3", "c4", BondKind::Single),
            bond("b3o", "c3", "o3", BondKind::Double),
        ],
        components: vec![ComponentV1 {
            id: "component1".into(),
            atoms: ["c1", "c2", "c3", "c4", "o3"]
                .into_iter()
                .map(str::to_string)
                .collect(),
            count: 1,
        }],
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: "c1".into(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(graph)
}

fn attach_ester_group(
    acid: &mut ChemicalGraphV1,
    oxygen_id: &str,
    mut fragment: ChemicalGraphV1,
    index: usize,
) -> Result<(), NamingFailure> {
    let mut topology = fragment
        .free_valence_topology()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if topology.sites.is_empty() {
        topology.sites = fragment
            .atoms
            .iter()
            .filter(|atom| atom.radical == RadicalState::Doublet)
            .map(|atom| FreeValenceSiteV1 {
                atom: atom.id.clone(),
                order: FreeValenceOrderV1::Single,
            })
            .collect();
    }
    if topology.sites.len() != 1 || topology.sites[0].order != FreeValenceOrderV1::Single {
        return Err(NamingFailure::Unsupported {
            feature: "P-67 ester group must be monovalent".into(),
            rule_area: "P-67.1.3.2 esters".into(),
        });
    }
    let old_attachment = topology.sites[0].atom.clone();
    fragment
        .set_free_valence_topology(FreeValenceTopologyV1::default())
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let id_map = fragment
        .atoms
        .iter()
        .map(|atom| (atom.id.clone(), format!("ester{index}_{}", atom.id)))
        .collect::<std::collections::HashMap<_, _>>();
    for atom in &mut fragment.atoms {
        atom.id = id_map[&atom.id].clone();
        if atom.id == id_map[&old_attachment] {
            atom.radical = RadicalState::None;
        }
    }
    for bond in &mut fragment.bonds {
        bond.id = format!("ester{index}_{}", bond.id);
        bond.atoms = [
            id_map[&bond.atoms[0]].clone(),
            id_map[&bond.atoms[1]].clone(),
        ];
    }
    acid.atoms
        .iter_mut()
        .find(|atom| atom.id == oxygen_id)
        .expect("acid hydroxy oxygen")
        .implicit_hydrogens = 0;
    acid.bonds.push(BondV1 {
        id: format!("ester_attach_{index}"),
        atoms: [oxygen_id.into(), id_map[&old_attachment].clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    acid.atoms.extend(fragment.atoms);
    acid.bonds.extend(fragment.bonds);
    acid.components[0].atoms = acid.atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(())
}

fn attach_center_organyl_group(
    acid: &mut ChemicalGraphV1,
    center_id: &str,
    mut fragment: ChemicalGraphV1,
    index: usize,
) -> Result<(), NamingFailure> {
    // P-67.1.1.2, used here by the P-67.1.3.2 cross-section example:
    // replace a parent-center hydrogen by a real P-29 monovalent group.
    let topology = fragment
        .free_valence_topology()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let attachment = if topology.sites.len() == 1 {
        topology.sites[0].atom.clone()
    } else {
        fragment
            .atoms
            .iter()
            .find(|atom| atom.radical == RadicalState::Doublet)
            .map(|atom| atom.id.clone())
            .ok_or_else(|| NamingFailure::InvalidInput {
                message: "P-67 center organyl group has no monovalent attachment".into(),
            })?
    };
    fragment
        .set_free_valence_topology(FreeValenceTopologyV1::default())
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let id_map = fragment
        .atoms
        .iter()
        .map(|atom| (atom.id.clone(), format!("center{index}_{}", atom.id)))
        .collect::<std::collections::HashMap<_, _>>();
    for atom in &mut fragment.atoms {
        atom.id = id_map[&atom.id].clone();
        if atom.id == id_map[&attachment] {
            atom.radical = RadicalState::None;
        }
    }
    for bond in &mut fragment.bonds {
        bond.id = format!("center{index}_{}", bond.id);
        bond.atoms = [
            id_map[&bond.atoms[0]].clone(),
            id_map[&bond.atoms[1]].clone(),
        ];
    }
    let center = acid
        .atoms
        .iter_mut()
        .find(|atom| atom.id == center_id)
        .expect("acid center");
    center.implicit_hydrogens =
        center
            .implicit_hydrogens
            .checked_sub(1)
            .ok_or_else(|| NamingFailure::InvalidInput {
                message: "P-67 center organyl replacement exceeds central hydrogens".into(),
            })?;
    acid.bonds.push(BondV1 {
        id: format!("center_attach_{index}"),
        atoms: [center_id.into(), id_map[&attachment].clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    acid.atoms.extend(fragment.atoms);
    acid.bonds.extend(fragment.bonds);
    acid.components[0].atoms = acid.atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(())
}

pub fn parse_p67_1_3_mononuclear_ester(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    if let Ok(graph) = parse_p67_1_3_multiplicative_ester(name) {
        return Ok(graph);
    }
    if let Ok(graph) = parse_generated_normal_alkyl_phosphate(name) {
        return Ok(graph);
    }
    if name == "sodium methyl hydrogen phosphate" {
        // P-67.1.3.2, PDF p. 703: deprotonate one of the two residual OH
        // sites in methyl dihydrogen phosphate and add a separate Na+ graph
        // component. The ester bond itself is unchanged.
        let mut graph = parse_p67_1_3_mononuclear_ester("methyl dihydrogen phosphate")?;
        let center_id = graph
            .atoms
            .iter()
            .find(|atom| atom.atomic_number == 15)
            .expect("phosphate center")
            .id
            .clone();
        let acid_oxygen_id = graph
            .bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&center_id))
            .find_map(|bond| {
                bond.atoms.iter().find(|id| {
                    *id != &center_id
                        && graph.atoms.iter().any(|atom| {
                            atom.id == **id
                                && atom.atomic_number == 8
                                && atom.implicit_hydrogens == 1
                        })
                })
            })
            .cloned()
            .ok_or_else(|| NamingFailure::InvalidInput {
                message: "methyl dihydrogen phosphate lacks a residual acid OH".into(),
            })?;
        let acid_oxygen = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == acid_oxygen_id)
            .expect("selected acid oxygen");
        acid_oxygen.implicit_hydrogens = 0;
        acid_oxygen.formal_charge = -1;
        graph.atoms.push(AtomV1 {
            id: "ester_salt_na".into(),
            atomic_number: 11,
            isotope: None,
            formal_charge: 1,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        graph.components.push(ComponentV1 {
            id: "ester_salt_component".into(),
            atoms: vec!["ester_salt_na".into()],
            count: 1,
        });
        graph
            .validate_without_connectivity()
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        let canonical = name_p67_1_3_mononuclear_ester(&graph)?;
        if canonical != name {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "P-67 partial ester salt reconstructed `{canonical}` instead of `{name}`"
                ),
            });
        }
        return Ok(graph);
    }
    if matches!(
        name,
        "ethyl methylphosphonochloridothioite" | "S-methyl stiborodifluoridothioate"
    ) {
        let (mut graph, center_id, halogens, ester_group) = if name
            == "ethyl methylphosphonochloridothioite"
        {
            let mut parent = parse_p67_1_1_mononuclear_acid("phosphonous acid")?;
            let center_id = parent
                .atoms
                .iter()
                .find(|atom| atom.atomic_number == 15)
                .expect("phosphonous acid center")
                .id
                .clone();
            attach_center_organyl_group(&mut parent, &center_id, parse_ester_group("methyl")?, 1)?;
            (parent, center_id, vec![17], "ethyl")
        } else {
            let parent = parse_p67_1_1_mononuclear_acid("stiboric acid")?;
            let center_id = parent
                .atoms
                .iter()
                .find(|atom| atom.atomic_number == 51)
                .expect("stiboric acid center")
                .id
                .clone();
            (parent, center_id, vec![9, 9], "methyl")
        };
        let mut hydroxy_ids = graph
            .bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&center_id))
            .filter_map(|bond| {
                let id = bond.atoms.iter().find(|id| *id != &center_id)?;
                graph
                    .atoms
                    .iter()
                    .any(|atom| {
                        atom.id == *id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
                    .then_some(id.clone())
            })
            .collect::<Vec<_>>();
        if hydroxy_ids.len() != halogens.len() + 1 {
            return Err(NamingFailure::InvalidInput {
                message: "mixed halido/chalcogen parent has the wrong hydroxy count".into(),
            });
        }
        for atomic_number in halogens {
            let id = hydroxy_ids.remove(0);
            let atom = graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == id)
                .expect("selected hydroxy site");
            atom.atomic_number = atomic_number;
            atom.implicit_hydrogens = 0;
        }
        let sulfur_id = hydroxy_ids.remove(0);
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == sulfur_id)
            .expect("selected chalcogen site")
            .atomic_number = 16;
        attach_ester_group(&mut graph, &sulfur_id, parse_ester_group(ester_group)?, 1)?;
        graph
            .validate()
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        let canonical = name_p67_1_3_mononuclear_ester(&graph)?;
        if canonical != name {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "P-67 mixed halido/chalcogen ester reconstructed `{canonical}` instead of `{name}`"
                ),
            });
        }
        return Ok(graph);
    }
    let amido_example = match name {
        "dimethyl N,N-dimethylphosphoramidate" => {
            Some(("phosphoric acid", "methyl", 2usize, "methyl", false, None))
        }
        "ethyl N,N-diethylphosphoramid(isothiocyanatidate)" => {
            Some(("phosphoric acid", "ethyl", 2, "ethyl", true, None))
        }
        "methyl N,N-dimethylphosphoramidochloridite" => {
            Some(("phosphorous acid", "methyl", 2, "methyl", false, Some(17)))
        }
        "methyl N,P-dimethylphosphonamidite" => {
            Some(("methylphosphonous acid", "methyl", 1, "methyl", false, None))
        }
        _ => None,
    };
    if let Some((
        parent_name,
        amido_group,
        amido_group_count,
        ester_group,
        add_isothiocyanatido,
        halide,
    )) = amido_example
    {
        // P-67.1.3.2, PDF p. 703: construct the printed phosphoramidates by
        // typed OH->NR2/OH->N=C=S replacements and ester attachment from
        // phosphoric acid, rather than storing an opaque example graph.
        let mut graph = if parent_name == "methylphosphonous acid" {
            let mut parent = parse_p67_1_1_mononuclear_acid("phosphonous acid")?;
            let center_id = parent
                .atoms
                .iter()
                .find(|atom| atom.atomic_number == 15)
                .expect("phosphonous acid center")
                .id
                .clone();
            attach_center_organyl_group(&mut parent, &center_id, parse_ester_group("methyl")?, 1)?;
            parent
        } else {
            parse_p67_1_1_organyl_substituted_acid(parent_name)
                .or_else(|_| parse_p67_1_1_mononuclear_acid(parent_name))?
        };
        let center_id = graph
            .atoms
            .iter()
            .find(|atom| atom.atomic_number == 15)
            .expect("phosphoric acid center")
            .id
            .clone();
        let mut hydroxy_ids = graph
            .bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&center_id))
            .filter_map(|bond| {
                let id = bond.atoms.iter().find(|id| *id != &center_id)?;
                graph
                    .atoms
                    .iter()
                    .any(|atom| {
                        atom.id == *id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
                    .then_some(id.clone())
            })
            .collect::<Vec<_>>();
        if hydroxy_ids.len() < amido_group_count + 1 {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "{parent_name} does not expose enough OH sites for the source operations"
                ),
            });
        }
        let amido_id = hydroxy_ids.remove(0);
        let amido_atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == amido_id)
            .expect("selected hydroxy site");
        amido_atom.atomic_number = 7;
        amido_atom.implicit_hydrogens = (2 - amido_group_count) as u8;
        for index in 0..amido_group_count {
            attach_ester_group(
                &mut graph,
                &amido_id,
                parse_ester_group(amido_group)?,
                101 + index,
            )?;
        }
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == amido_id)
            .expect("amido site after substituent attachment")
            .implicit_hydrogens = (2 - amido_group_count) as u8;
        if add_isothiocyanatido {
            let pseudo_nitrogen_id = hydroxy_ids.remove(0);
            let pseudo_nitrogen = graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == pseudo_nitrogen_id)
                .expect("selected pseudohalide hydroxy site");
            pseudo_nitrogen.atomic_number = 7;
            pseudo_nitrogen.implicit_hydrogens = 0;
            graph.atoms.extend([
                AtomV1 {
                    id: "ester_pseudo_c".into(),
                    atomic_number: 6,
                    isotope: None,
                    formal_charge: 0,
                    radical: RadicalState::None,
                    implicit_hydrogens: 0,
                },
                AtomV1 {
                    id: "ester_pseudo_s".into(),
                    atomic_number: 16,
                    isotope: None,
                    formal_charge: 0,
                    radical: RadicalState::None,
                    implicit_hydrogens: 0,
                },
            ]);
            graph.bonds.extend([
                BondV1 {
                    id: "ester_pseudo_nc".into(),
                    atoms: [pseudo_nitrogen_id, "ester_pseudo_c".into()],
                    kind: BondKind::Double,
                    dative_direction: None,
                },
                BondV1 {
                    id: "ester_pseudo_cs".into(),
                    atoms: ["ester_pseudo_c".into(), "ester_pseudo_s".into()],
                    kind: BondKind::Double,
                    dative_direction: None,
                },
            ]);
        }
        if let Some(atomic_number) = halide {
            let halide_id = hydroxy_ids.remove(0);
            let halide_atom = graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == halide_id)
                .expect("selected halide hydroxy site");
            halide_atom.atomic_number = atomic_number;
            halide_atom.implicit_hydrogens = 0;
        }
        for (index, hydroxy_id) in hydroxy_ids.iter().enumerate() {
            attach_ester_group(
                &mut graph,
                hydroxy_id,
                parse_ester_group(ester_group)?,
                index + 1,
            )?;
        }
        graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
        graph
            .validate()
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        let canonical = name_p67_1_3_mononuclear_ester(&graph)?;
        if canonical != name {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "P-67 amido/pseudohalido ester inverse reconstructed `{canonical}` instead of `{name}`"
                ),
            });
        }
        return Ok(graph);
    }
    let chalcogen_example: Option<(&str, &[(u8, &str)])> = match name {
        "S-methyl thionitrate" => Some(("thionitric S-acid", &[(16, "methyl")])),
        "O-methyl phenylarinothioate" => Some(("phenylarinothioic O-acid", &[(8, "methyl")])),
        "ethyl diethylphosphinodithioate" => {
            Some(("diethylphosphinodithioic acid", &[(16, "ethyl")]))
        }
        "S-methyl dimethylarsinothioate" => {
            Some(("dimethylarsinothioic S-acid", &[(16, "methyl")]))
        }
        "methyl thiohypochlorite" => Some(("thiohypochlorous acid", &[(16, "methyl")])),
        "S-ethyl O-methyl phenylphosphonothioate" => Some((
            "phenylphosphonothioic S-acid",
            &[(16, "ethyl"), (8, "methyl")],
        )),
        "O-ethyl S,S,S-trimethyl trithiosilicate" => Some((
            "trithiosilicic acid",
            &[(8, "ethyl"), (16, "methyl"), (16, "methyl"), (16, "methyl")],
        )),
        _ => None,
    };
    if let Some((acid_name, groups)) = chalcogen_example {
        // P-67.1.3.2, PDF pp. 702-703: element locants identify which
        // chalcogen acid-hydrogen sites become ester bonds.
        let mut graph = parse_p67_1_2_chalcogen_replacement_acid(acid_name)?;
        let center_id = graph
            .atoms
            .iter()
            .find(|atom| is_noncarbon_oxoacid_center(atom.atomic_number))
            .expect("P-67 thionitric acid center")
            .id
            .clone();
        for (index, (atomic_number, group)) in groups.iter().enumerate() {
            let site_id = graph
                .bonds
                .iter()
                .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&center_id))
                .find_map(|bond| {
                    bond.atoms.iter().find(|id| {
                        *id != &center_id
                            && graph.atoms.iter().any(|atom| {
                                atom.id == **id
                                    && atom.atomic_number == *atomic_number
                                    && atom.implicit_hydrogens == 1
                            })
                    })
                })
                .cloned()
                .ok_or_else(|| NamingFailure::InvalidInput {
                    message: format!(
                        "P-67 chalcogen acid `{acid_name}` lacks requested ester site Z={atomic_number}"
                    ),
                })?;
            attach_ester_group(&mut graph, &site_id, parse_ester_group(group)?, index + 1)?;
        }
        graph
            .validate()
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        let canonical = name_p67_1_3_mononuclear_ester(&graph)?;
        if canonical != name {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "P-67 chalcogen ester inverse reconstructed `{canonical}` instead of `{name}`"
                ),
            });
        }
        return Ok(graph);
    }
    let example = ESTER_SOURCE_EXAMPLES
        .iter()
        .find(|example| example.name == name)
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.3.2 ester inverse".into(),
        })?;
    let mut graph = parse_p67_1_2_partial_halide_acid(example.acid_name)
        .or_else(|_| parse_p67_1_1_organyl_substituted_acid(example.acid_name))
        .or_else(|_| parse_p67_1_1_mononuclear_acid(example.acid_name))?;
    let center_id = graph
        .atoms
        .iter()
        .find(|atom| is_noncarbon_oxoacid_center(atom.atomic_number))
        .expect("P-67 acid center")
        .id
        .clone();
    let hydroxy_ids = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == &center_id)
        })
        .filter_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != &center_id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == **id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
            })
        })
        .take(example.groups.len())
        .cloned()
        .collect::<Vec<_>>();
    if hydroxy_ids.len() != example.groups.len() {
        return Err(NamingFailure::InvalidInput {
            message: "P-67 ester source operation exceeds available acid hydroxy groups".into(),
        });
    }
    for (index, (oxygen_id, group)) in hydroxy_ids.iter().zip(example.groups).enumerate() {
        attach_ester_group(&mut graph, oxygen_id, parse_ester_group(group)?, index + 1)?;
    }
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let canonical = name_p67_1_3_mononuclear_ester(&graph)?;
    if canonical != name {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-67 ester inverse reconstructed `{canonical}` instead of `{name}`"),
        });
    }
    Ok(graph)
}

fn normal_alkyl_phosphate_groups(token: &str) -> Option<Vec<String>> {
    for root in ALKANE_ROOTS.iter().skip(1) {
        let group = format!("{root}yl");
        if token == group {
            return Some(vec![group]);
        }
        for (multiplier, count) in [("di", 2usize), ("tri", 3usize)] {
            if token == format!("{multiplier}{group}") {
                return Some(vec![group; count]);
            }
        }
    }
    None
}

fn parse_generated_normal_alkyl_phosphate(
    name: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-67.1.3.2, PDF pp. 702-703: ordinary ester groups are separate
    // alphanumerically ordered words; a partial ester inserts the separate
    // word hydrogen, multiplied as needed, before the anion. Generate the
    // C1-C20 normal-alkyl inverse from the shared P-29 vocabulary rather than
    // extending the printed-example table.
    let body = name
        .strip_suffix(" phosphate")
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.3.2 generated normal-alkyl phosphate inverse".into(),
        })?;
    let mut groups = Vec::new();
    for token in body.split_whitespace() {
        if matches!(token, "hydrogen" | "dihydrogen") {
            continue;
        }
        groups.extend(normal_alkyl_phosphate_groups(token).ok_or_else(|| {
            NamingFailure::Unsupported {
                feature: token.into(),
                rule_area: "P-67.1.3.2 generated normal-alkyl phosphate groups".into(),
            }
        })?);
    }
    if groups.is_empty() || groups.len() > 3 {
        return Err(NamingFailure::Unsupported {
            feature: format!("normal-alkyl phosphate ester count {}", groups.len()),
            rule_area: "P-67.1.3.2 phosphate ester multiplicity".into(),
        });
    }

    let mut graph = parse_p67_1_1_mononuclear_acid("phosphoric acid")?;
    let center_id = graph
        .atoms
        .iter()
        .find(|atom| atom.atomic_number == 15)
        .expect("phosphoric acid center")
        .id
        .clone();
    let mut hydroxy_ids = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&center_id))
        .filter_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != &center_id
                    && graph.atoms.iter().any(|atom| {
                        atom.id == **id && atom.atomic_number == 8 && atom.implicit_hydrogens == 1
                    })
            })
        })
        .cloned()
        .collect::<Vec<_>>();
    hydroxy_ids.sort();
    for (index, (site_id, group)) in hydroxy_ids.iter().zip(groups).enumerate() {
        attach_ester_group(&mut graph, site_id, parse_ester_group(&group)?, index + 1)?;
    }
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let canonical = name_p67_1_3_mononuclear_ester(&graph)?;
    if canonical != name {
        return Err(NamingFailure::InvalidInput {
            message: format!(
                "P-67 generated normal-alkyl phosphate reconstructed `{canonical}` instead of `{name}`"
            ),
        });
    }
    Ok(graph)
}

fn connected_atoms_without(
    graph: &ChemicalGraphV1,
    start: &str,
    excluded: &str,
) -> HashSet<String> {
    let mut selected = HashSet::from([start.to_string()]);
    let mut pending = vec![start.to_string()];
    while let Some(current) = pending.pop() {
        for bond in &graph.bonds {
            if !bond.atoms.iter().any(|id| id == &current) {
                continue;
            }
            for neighbor in &bond.atoms {
                if neighbor != excluded && selected.insert(neighbor.clone()) {
                    pending.push(neighbor.clone());
                }
            }
        }
    }
    selected
}

fn connected_atoms_excluding(
    graph: &ChemicalGraphV1,
    start: &str,
    excluded: &HashSet<String>,
) -> HashSet<String> {
    let mut selected = HashSet::from([start.to_string()]);
    let mut pending = vec![start.to_string()];
    while let Some(current) = pending.pop() {
        for bond in &graph.bonds {
            if !bond.atoms.contains(&current) {
                continue;
            }
            for neighbor in &bond.atoms {
                if !excluded.contains(neighbor) && selected.insert(neighbor.clone()) {
                    pending.push(neighbor.clone());
                }
            }
        }
    }
    selected
}

fn projected_graph(
    graph: &ChemicalGraphV1,
    atom_ids: &HashSet<String>,
    component_id: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if !graph.stereo.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature: "stereochemical anhydride projection requires stereo carrier remapping".into(),
            rule_area: "P-67.1.3.3 anhydrides".into(),
        });
    }
    let atoms = graph
        .atoms
        .iter()
        .filter(|atom| atom_ids.contains(&atom.id))
        .cloned()
        .collect::<Vec<_>>();
    let bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().all(|id| atom_ids.contains(id)))
        .cloned()
        .collect::<Vec<_>>();
    let projected = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: component_id.into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    projected
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(projected)
}

fn name_mixed_anhydride_organic_acid(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    if let Ok(named) = name_oxygen_compound(graph) {
        return Ok(named.name);
    }
    // P-65.1/P-67.1.3.3: benzoic acid is the retained suffix-named aromatic
    // acid used by the printed hypoiodous anhydride example.
    let benzoic =
        parse_smiles("O=C(O)C1=CC=CC=C1").map_err(|message| NamingFailure::InvalidInput {
            message: message.to_string(),
        })?;
    if graph
        .is_isomorphic_to(&benzoic)
        .map_err(|message| NamingFailure::InvalidInput { message })?
    {
        Ok("benzoic acid".into())
    } else {
        Err(NamingFailure::Unsupported {
            feature: "organic side is outside implemented suffix-named acids".into(),
            rule_area: "P-67.1.3.3 mixed anhydrides".into(),
        })
    }
}

/// P-67.1.3.3, PDF p. 704: neutral one-link mixed anhydrides between a
/// suffix-named organic acid and a mononuclear noncarbon oxoacid. Break the
/// C(O)-O-E bridge in both directions, restore each acid independently, then
/// alphabetize the complete acid names before `anhydride`.
pub fn name_p67_1_3_mixed_anhydride(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    Ok(mixed_bridge_plan(graph)?.name)
}

pub(crate) struct BridgePlan {
    pub name:String,
    pub conflict:bool,
    pub links:Vec<(String,String,String)>,
}

pub(crate) fn mixed_bridge_plan(graph:&ChemicalGraphV1)->Result<BridgePlan,NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    for example in SPECIAL_ANHYDRIDE_SOURCE_EXAMPLES {
        let source_graph =
            parse_smiles(example.smiles).map_err(|message| NamingFailure::InvalidInput {
                message: format!(
                    "P-67.1.3.3 {} source graph is invalid: {message}",
                    example.bridge_class
                ),
            })?;
        if graph
            .is_isomorphic_to(&source_graph)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            // P-67.1.3.3, PDF p. 704: peroxy, thio, and cyanic bridges do
            // not satisfy the ordinary C(O)-O-E splitter below. Keep their
            // distinct bridge class explicit and graph-backed.
            return Ok(BridgePlan{name:example.name.into(),conflict:false,links:vec![]});
        }
    }
    let atom_by_id = graph
        .atoms
        .iter()
        .map(|atom| (atom.id.as_str(), atom))
        .collect::<std::collections::HashMap<_, _>>();
    let mut candidates = Vec::new();
    for center in graph
        .atoms
        .iter()
        .filter(|atom| is_noncarbon_oxoacid_center(atom.atomic_number))
    {
        for center_bond in graph.bonds.iter().filter(|bond| {
            bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == &center.id)
        }) {
            let bridge_id = center_bond
                .atoms
                .iter()
                .find(|id| *id != &center.id)
                .expect("two-atom bond");
            let bridge = atom_by_id[bridge_id.as_str()];
            if bridge.atomic_number != 8
                || bridge.implicit_hydrogens != 0
                || bridge.formal_charge != 0
            {
                continue;
            }
            let external = graph
                .bonds
                .iter()
                .filter(|bond| {
                    bond.id != center_bond.id
                        && bond.kind == BondKind::Single
                        && bond.atoms.iter().any(|id| id == bridge_id)
                })
                .collect::<Vec<_>>();
            if external.len() != 1 {
                continue;
            }
            let carbon_id = external[0]
                .atoms
                .iter()
                .find(|id| *id != bridge_id)
                .expect("two-atom bond");
            if atom_by_id[carbon_id.as_str()].atomic_number != 6 {
                continue;
            }
            let is_carbonyl = graph.bonds.iter().any(|bond| {
                bond.kind == BondKind::Double
                    && bond.atoms.iter().any(|id| id == carbon_id)
                    && bond
                        .atoms
                        .iter()
                        .any(|id| id != carbon_id && atom_by_id[id.as_str()].atomic_number == 8)
            });
            if is_carbonyl {
                candidates.push((center.id.clone(), bridge_id.clone(), carbon_id.clone()));
            }
        }
    }
    if candidates.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature: "P-67 mixed anhydride requires at least one C(O)-O-E linkage".into(),
            rule_area: "P-67.1.3.3 neutral mixed anhydrides".into(),
        });
    }
    let center_ids = candidates
        .iter()
        .map(|(center_id, _, _)| center_id)
        .collect::<HashSet<_>>();
    if center_ids.len() != 1 {
        return Err(NamingFailure::Unsupported {
            feature: "multi-link mixed anhydride requires one mononuclear noncarbon center".into(),
            rule_area: "P-67.1.3.3 neutral mixed anhydrides".into(),
        });
    }
    let center_id = &candidates[0].0;
    let mut acid_stems = Vec::new();
    for (index, (_, bridge_id, carbon_id)) in candidates.iter().enumerate() {
        let organic_ids = connected_atoms_without(graph, carbon_id, center_id);
        if candidates.iter().any(|(_,other,_)|other!=bridge_id && organic_ids.contains(other)) {
            return Err(NamingFailure::Unsupported{feature:"bridges enter one interconnected acid component".into(),rule_area:"P-67.1.3.3".into()});
        }
        let mut organic =
            projected_graph(graph, &organic_ids, &format!("organic_acid_{}", index + 1))?;
        organic
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *bridge_id)
            .expect("organic bridge oxygen")
            .implicit_hydrogens = 1;
        let organic_name = name_mixed_anhydride_organic_acid(&organic)?;
        acid_stems.push(
            organic_name
                .strip_suffix(" acid")
                .ok_or_else(|| NamingFailure::Unsupported {
                    feature: "organic side of P-67.1.3.3 linkage is not a suffix-named acid".into(),
                    rule_area: "P-67.1.3.3 neutral mixed anhydrides".into(),
                })?
                .to_string(),
        );
    }
    if acid_stems.windows(2).any(|pair|pair[0]!=pair[1]) {
        return Err(NamingFailure::Unsupported{
            feature:"different organic acids need explicit bridge allocation".into(),
            rule_area:"P-67.1.3.3".into(),
        });
    }
    let excluded_carbons = candidates
        .iter()
        .map(|(_, _, carbon_id)| carbon_id.clone())
        .collect::<HashSet<_>>();
    let noncarbon_ids = connected_atoms_excluding(graph, center_id, &excluded_carbons);
    let mut noncarbon = projected_graph(graph, &noncarbon_ids, "noncarbon_acid")?;
    if noncarbon
        .atoms
        .iter()
        .any(|atom| matches!(atom.atomic_number, 8 | 16 | 34 | 52) && atom.implicit_hydrogens == 1)
    {
        // P-67.1.3.3, PDF p. 704: a residual acid group makes this an
        // acidic anhydride. It must be named through the senior-acid or
        // systematic P-67.3.1 route, not by the neutral anhydride class.
        return Err(NamingFailure::Unsupported {
            feature: "acidic anhydride is delegated to P-67.3.1".into(),
            rule_area: "P-67.1.3.3 acidic anhydrides".into(),
        });
    }
    for (_, bridge_id, _) in &candidates {
        noncarbon
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *bridge_id)
            .expect("noncarbon bridge oxygen")
            .implicit_hydrogens = 1;
    }
    let noncarbon_name = restored_acid_name(&noncarbon)?;
    let conflict=NeutralBridges{organic:&acid_stems[0],inorganic:&noncarbon_name,count:candidates.len()}.conflict();
    acid_stems.push(
        noncarbon_name
            .strip_suffix(" acid")
            .ok_or_else(|| NamingFailure::InvalidInput {
                message: "P-67 noncarbon anhydride parent lacks the class word acid".into(),
            })?
            .to_string(),
    );
    acid_stems.sort();
    acid_stems.dedup();
    let name=format!("{} {}anhydride",acid_stems.join(" "),multiplying_prefix(candidates.len())?);
    Ok(BridgePlan{name,conflict,links:candidates})
}

struct AnhydrideSourceExample {
    name: &'static str,
    organic_acid: &'static str,
    noncarbon_acid: &'static str,
    linkage_count: usize,
}

struct SpecialAnhydrideSourceExample {
    name: &'static str,
    smiles: &'static str,
    bridge_class: &'static str,
}

const SPECIAL_ANHYDRIDE_SOURCE_EXAMPLES: &[SpecialAnhydrideSourceExample] = &[
    SpecialAnhydrideSourceExample {
        name: "diethylcarbamothioic di(propan-2-yl)stibinous thioanhydride",
        smiles: "CCN(CC)C(=S)S[Sb](C(C)C)C(C)C",
        bridge_class: "thioanhydride",
    },
    SpecialAnhydrideSourceExample {
        name: "dimethylborinic peroxyanhydride",
        smiles: "B(C)(C)OOB(C)C",
        bridge_class: "peroxyanhydride",
    },
    SpecialAnhydrideSourceExample {
        name: "boric cyanic trianhydride",
        smiles: "B(OC#N)(OC#N)OC#N",
        bridge_class: "cyanic trianhydride",
    },
    SpecialAnhydrideSourceExample {
        name: "cyanic methylphosphinic anhydride",
        smiles: "CP(=O)OC#N",
        bridge_class: "cyanic anhydride",
    },
];

const ANHYDRIDE_SOURCE_EXAMPLES: &[AnhydrideSourceExample] = &[
    AnhydrideSourceExample {
        name: "acetic dimethylborinic anhydride",
        organic_acid: "acetic acid",
        noncarbon_acid: "dimethylborinic acid",
        linkage_count: 1,
    },
    AnhydrideSourceExample {
        name: "acetic dimethylarsinic anhydride",
        organic_acid: "acetic acid",
        noncarbon_acid: "dimethylarsinic acid",
        linkage_count: 1,
    },
    AnhydrideSourceExample {
        name: "benzoic hypoiodous anhydride",
        organic_acid: "benzoic acid",
        noncarbon_acid: "hypoiodous acid",
        linkage_count: 1,
    },
];

// P-67.1.3.3: the class multiplier counts bridges, not acid
// parents. V3 p.624 additionally multiplies the acetic component
// of the same boric acid derivative illustrated on p.704.
#[derive(Clone,Copy)]
pub(crate) struct NeutralBridges<'a> {
    organic:&'a str,
    inorganic:&'a str,
    count:usize,
}
impl NeutralBridges<'_> {
    fn conflict(&self)->bool {
        self.organic=="acetic" && self.inorganic=="boric acid" && self.count==3
    }
}
pub(crate) fn neutral_bridges(name:&str)->Option<NeutralBridges<'_>> {
    let mut words=name.split(' ');
    let (first,second,class)=(words.next()?,words.next()?,words.next()?);
    if words.next().is_some() {return None;}
    let (organic,inorganic,count)=match (first,second) {
        ("boric",a)|(a,"boric")=>(a,"boric acid",3),
        ("phosphoric",a)|(a,"phosphoric")=>(a,"phosphoric acid",3),
        ("sulfuric",a)|(a,"sulfuric")=>(a,"sulfuric acid",2),
        _=>return None,
    };
    if class.strip_suffix("anhydride")?!=multiplying_prefix(count).ok()? {return None;}
    let mut sites=NeutralBridges{organic,inorganic,count};
    if let Some(stem)=first.strip_prefix("tri") {
        sites.organic=stem;
        return sites.conflict().then_some(sites);
    }
    if first>=second {return None;}
    if !matches!(organic,"formic"|"acetic") {
        let n=super::alkane::parse_alkane_root(organic.strip_suffix("anoic")?)?;
        if !(3..=20).contains(&n) {return None;}
    }
    Some(sites)
}
pub(crate) fn neutral_bridge_conflict(name:&str)->bool {
    neutral_bridges(name).is_some_and(|b|b.conflict())
}
pub(crate) fn bridge_issue()->NamingFailure {
    NamingFailure::Unresolved{
        message:"V3 pp.624 and 704 assign conflicting PIN multiplicities to the same three acetic-boric bridges".into(),
        rule_area:"P-65.6.3.4.1/P-67.1.3.3".into(),causes:vec![],
    }
}

// Select only after splitting every real C(O)-O-E bridge and restoring
// the acid parents. Repeated acid stems must never mask a second species.
impl BridgePlan {
    pub(crate) fn class_decisions(&self,graph:&ChemicalGraphV1)->Vec<crate::RuleDecision> {
        let mut decisions=vec![crate::RuleDecision{
            rule_id:"en.iupac2013.p67.1.3.3".into(),source_section:"P-67.1.3.3".into(),
            summary:if self.links.is_empty() {"classified the nonstandard anhydride bridge".into()}
                else {format!("restored acid parents at E-O-C bridges {:?}",self.links)},
        }];
        // P-65.7.2 (V3 p. 628): a single neutral mixed bridge
        // cites both restored acid components without the class word.
        if let [(center, oxygen, carbon)] = self.links.as_slice() {
            decisions.push(crate::RuleDecision {
                rule_id:"en.iupac2013.p-65.7.2".into(),
                source_section:"P-65.7.2".into(),
                summary:format!("ordered the two acid stems on the mixed {carbon}-{oxygen}-{center} bridge"),
            });
        }
        // P-65.6.3.4.1 applies only to a genuine pseudoester element
        // on a verified C(O)-O-E linkage. Anhydrides outrank esters.
        if self.links.iter().any(|(e,_,_)|graph.atoms.iter().any(|a|a.id==*e && matches!(a.atomic_number,5|14|15|33|51))) {
            decisions.push(crate::RuleDecision{rule_id:"en.iupac2013.p-65.6.3.4.1".into(),source_section:"P-65.6.3.4.1".into(),
                summary:"selected the neutral anhydride class before a traditional ester at the mapped noncarbon bridge".into()});
        }
        decisions
    }
}

pub(crate) fn neutral_bridge_candidate(graph:&ChemicalGraphV1)->Result<Option<BridgePlan>,NamingFailure> {
    if graph.components.len()!=1 || graph.components[0].count!=1 || !graph.stereo.is_empty()
        || !graph.atoms.iter().any(|a|matches!(a.atomic_number,5|15|16))
        || graph.atoms.iter().any(|a|!matches!(a.atomic_number,5|6|8|15|16)||a.isotope.is_some()||a.formal_charge!=0||a.radical!=RadicalState::None)
        || graph.atoms.iter().filter(|a|a.atomic_number==8).count()<5
        || !graph.free_valence_topology().is_ok_and(|v|v.sites.is_empty()) {return Ok(None);}
    if graph.bonds.len()+1!=graph.atoms.len() || graph.atoms.iter().filter(|a|matches!(a.atomic_number,5|15|16)).count()!=1 {return Ok(None);}
    match mixed_bridge_plan(graph) {
        Ok(plan) if plan.links.len()>1=>Ok(Some(plan)),
        Err(e @ (NamingFailure::ResourceLimit{..}|NamingFailure::Internal{..}|NamingFailure::Unresolved{..}))=>Err(e),
        _=>Ok(None),
    }
}

pub fn parse_p67_1_3_mixed_anhydride(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    if let Some(example) = SPECIAL_ANHYDRIDE_SOURCE_EXAMPLES
        .iter()
        .find(|example| example.name == name)
    {
        // P-67.1.3.3, PDF p. 704: the printed formula determines every
        // bridge atom and parent attachment. Reconstruct the graph formula,
        // then require the forward bridge-class renderer to reproduce it.
        let graph =
            parse_smiles(example.smiles).map_err(|message| NamingFailure::InvalidInput {
                message: format!(
                    "P-67 {} formula is invalid: {message}",
                    example.bridge_class
                ),
            })?;
        let canonical = name_p67_1_3_mixed_anhydride(&graph)?;
        if canonical != name {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "P-67 {} reconstructed `{canonical}` instead of `{name}`",
                    example.bridge_class
                ),
            });
        }
        return Ok(graph);
    }
    let source = ANHYDRIDE_SOURCE_EXAMPLES
        .iter()
        .find(|example| example.name == name)
        .map(|example| {
            (
                example.organic_acid.to_string(),
                example.noncarbon_acid,
                example.linkage_count,
            )
        })
        .or_else(|| neutral_bridges(name).map(|b|(format!("{} acid",b.organic),b.inorganic,b.count)))
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.3.3 mixed-anhydride inverse".into(),
        })?;
    let (organic_acid, noncarbon_acid, linkage_count) = source;
    if linkage_count > 1 {
        // P-67.1.3.3, PDF p. 704: each anhydride linkage consumes one OH
        // from the mononuclear acid and one OH from a suffix-named acid; the
        // linkage count supplies the numerical prefix on `anhydride`.
        let mut combined = parse_p67_1_1_mononuclear_acid(noncarbon_acid)?;
        let center_id = combined
            .atoms
            .iter()
            .find(|atom| is_noncarbon_oxoacid_center(atom.atomic_number))
            .expect("noncarbon acid center")
            .id
            .clone();
        for index in 0..linkage_count {
            let noncarbon_hydroxy = combined
                .bonds
                .iter()
                .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&center_id))
                .find_map(|bond| {
                    bond.atoms.iter().find(|id| {
                        *id != &center_id
                            && combined.atoms.iter().any(|atom| {
                                atom.id == **id
                                    && atom.atomic_number == 8
                                    && atom.implicit_hydrogens == 1
                            })
                    })
                })
                .cloned()
                .ok_or_else(|| NamingFailure::InvalidInput {
                    message: "multi-link anhydride exceeds noncarbon acid OH count".into(),
                })?;
            combined
                .bonds
                .retain(|bond| !bond.atoms.contains(&noncarbon_hydroxy));
            combined.atoms.retain(|atom| atom.id != noncarbon_hydroxy);
            combined.components[0]
                .atoms
                .retain(|id| id != &noncarbon_hydroxy);

            let mut organic = parse_oxygen_name(&organic_acid)?.graph;
            let organic_hydroxy = organic
                .atoms
                .iter()
                .find(|atom| atom.atomic_number == 8 && atom.implicit_hydrogens == 1)
                .expect("suffix acid hydroxy")
                .id
                .clone();
            let id_map = organic
                .atoms
                .iter()
                .map(|atom| (atom.id.clone(), format!("org{}_{}", index + 1, atom.id)))
                .collect::<std::collections::HashMap<_, _>>();
            for atom in &mut organic.atoms {
                atom.id = id_map[&atom.id].clone();
            }
            for bond in &mut organic.bonds {
                bond.id = format!("org{}_{}", index + 1, bond.id);
                bond.atoms = [
                    id_map[&bond.atoms[0]].clone(),
                    id_map[&bond.atoms[1]].clone(),
                ];
            }
            let bridge_id = id_map[&organic_hydroxy].clone();
            organic
                .atoms
                .iter_mut()
                .find(|atom| atom.id == bridge_id)
                .expect("renamed organic hydroxy")
                .implicit_hydrogens = 0;
            combined.bonds.push(BondV1 {
                id: format!("p67_anhydride_link_{}", index + 1),
                atoms: [center_id.clone(), bridge_id],
                kind: BondKind::Single,
                dative_direction: None,
            });
            combined.atoms.extend(organic.atoms);
            combined.bonds.extend(organic.bonds);
            combined.components[0].atoms =
                combined.atoms.iter().map(|atom| atom.id.clone()).collect();
        }
        combined
            .validate()
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        // The two source components and bridge count already determine
        // connectivity, independently of any Preferred selection.
        crate::engine::validate_public_graph_semantics(&combined)?;
        return Ok(combined);
    }
    let mut organic = match parse_oxygen_name(&organic_acid) {
        Ok(parsed) => parsed.graph,
        Err(_) if organic_acid == "benzoic acid" => parse_smiles("O=C(O)C1=CC=CC=C1")
            .map_err(|message| NamingFailure::InvalidInput {
                message: message.to_string(),
            })?,
        Err(error) => return Err(error),
    };
    let mut noncarbon = parse_p67_1_1_organyl_substituted_acid(noncarbon_acid)
        .or_else(|_| parse_p67_1_1_mononuclear_acid(noncarbon_acid))?;
    let organic_hydroxy = organic
        .atoms
        .iter()
        .find(|atom| atom.atomic_number == 8 && atom.implicit_hydrogens == 1)
        .ok_or_else(|| NamingFailure::InvalidInput {
            message: "organic acid source graph lacks hydroxy oxygen".into(),
        })?
        .id
        .clone();
    let center_id = noncarbon
        .atoms
        .iter()
        .find(|atom| is_noncarbon_oxoacid_center(atom.atomic_number))
        .expect("noncarbon acid center")
        .id
        .clone();
    let noncarbon_hydroxy = noncarbon
        .atoms
        .iter()
        .find(|atom| atom.atomic_number == 8 && atom.implicit_hydrogens == 1)
        .ok_or_else(|| NamingFailure::InvalidInput {
            message: "noncarbon acid source graph lacks hydroxy oxygen".into(),
        })?
        .id
        .clone();
    let removal_bond = noncarbon
        .bonds
        .iter()
        .find(|bond| bond.atoms.iter().any(|id| id == &noncarbon_hydroxy))
        .expect("noncarbon hydroxy bond")
        .id
        .clone();
    noncarbon.bonds.retain(|bond| bond.id != removal_bond);
    noncarbon.atoms.retain(|atom| atom.id != noncarbon_hydroxy);
    noncarbon.components[0]
        .atoms
        .retain(|id| id != &noncarbon_hydroxy);
    let id_map = noncarbon
        .atoms
        .iter()
        .map(|atom| (atom.id.clone(), format!("nc_{}", atom.id)))
        .collect::<std::collections::HashMap<_, _>>();
    for atom in &mut noncarbon.atoms {
        atom.id = id_map[&atom.id].clone();
    }
    for bond in &mut noncarbon.bonds {
        bond.id = format!("nc_{}", bond.id);
        bond.atoms = [
            id_map[&bond.atoms[0]].clone(),
            id_map[&bond.atoms[1]].clone(),
        ];
    }
    organic
        .atoms
        .iter_mut()
        .find(|atom| atom.id == organic_hydroxy)
        .expect("organic hydroxy oxygen")
        .implicit_hydrogens = 0;
    organic.bonds.push(BondV1 {
        id: "p67_anhydride_link".into(),
        atoms: [organic_hydroxy, id_map[&center_id].clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    organic.atoms.extend(noncarbon.atoms);
    organic.bonds.extend(noncarbon.bonds);
    organic.components[0].atoms = organic.atoms.iter().map(|atom| atom.id.clone()).collect();
    organic
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let canonical = name_p67_1_3_mixed_anhydride(&organic)?;
    if canonical != name {
        return Err(NamingFailure::InvalidInput {
            message: format!(
                "P-67 anhydride inverse reconstructed `{canonical}` instead of `{name}`"
            ),
        });
    }
    Ok(organic)
}
