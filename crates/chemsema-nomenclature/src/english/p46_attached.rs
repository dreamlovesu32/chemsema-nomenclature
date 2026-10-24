//! P-46.3 attachment-context stereochemistry.
//!
//! A free substituent can lack a descriptor at its free-valence atom because
//! the fourth ligand is not known yet.  P-46.3.1-.2 explicitly show that
//! attaching the selected substituent to a parent can create a stereogenic
//! center and make the descriptor citable.  This module implements that
//! contextual transition for the printed trimethylsilane construction.

use std::collections::{HashSet, VecDeque};

use crate::graph::{
    AtomV1, BondKind, BondV1, ChemicalGraphV1, ComponentV1, ExtendedStereoClassV1, RadicalState,
    StereoCarrierV1, StereoElementV1,
};
use crate::{
    NameKind, NameParseResult, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

use super::stereo::{p46_add_attachment_rs_descriptor, p46_rs_descriptor_for_center};
use super::{name_p29_acyclic_prefix, name_stereochemical_compound, parse_stereochemical_name};

const P46_TRIMETHYLSILANE_ENDING: &str = "]trimethylsilane";
const P46_SILINE_ENDING: &str = "]siline";

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-46.3.2 attachment-context stereochemistry".into(),
    }
}

fn decisions() -> Vec<RuleDecision> {
    vec![
        RuleDecision {
            rule_id: "en.iupac2013.p46.3.2".into(),
            source_section: "P-46.3.2".into(),
            summary: "selected the principal substituent chain by its greater number of R chirality centers and deferred the free-valence-center descriptor until attachment".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p46.3.2.attachment".into(),
            source_section: "P-46.3.2".into(),
            summary: "assigned the locanted lowercase pseudoasymmetric descriptor only after trimethylsilane supplied the previously unknown fourth ligand".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p68.2.1".into(),
            source_section: "P-68.2.1".into(),
            summary: "used silane as the mononuclear Group-14 parent hydride in the cross-chapter product name".into(),
        },
    ]
}

fn siline_decisions() -> Vec<RuleDecision> {
    vec![
        RuleDecision {
            rule_id: "en.iupac2013.p46.3.1".into(),
            source_section: "P-46.3.1".into(),
            summary: "selected the principal substituent chain containing the greater number of Z double bonds and deferred configuration at its free-valence atom".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p46.3.1.attachment".into(),
            source_section: "P-46.3.1".into(),
            summary: "assigned R/S at the substituent attachment center only after the siline parent supplied the fourth ligand".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p31.2.3.2".into(),
            source_section: "P-31.2.3.2".into(),
            summary: "used the preferred mancude parent hydride name siline for the external parent".into(),
        },
    ]
}

fn parse_locanted_pseudo_descriptor(item: &str) -> Option<(usize, char)> {
    let descriptor = item.chars().last()?;
    if !matches!(descriptor, 'r' | 's') {
        return None;
    }
    let locant = item[..item.len() - descriptor.len_utf8()]
        .parse::<usize>()
        .ok()?;
    (locant > 0).then_some((locant, descriptor))
}

fn split_attachment_descriptor(prefix: &str) -> Result<(String, usize, char), NamingFailure> {
    let close = prefix
        .find(")-")
        .ok_or_else(|| invalid("P-46.3.2 attached prefix requires a descriptor block"))?;
    if !prefix.starts_with('(') {
        return Err(invalid(
            "P-46.3.2 attached prefix descriptor block must start with '('",
        ));
    }
    let mut ordinary = Vec::new();
    let mut pseudo = None;
    for item in prefix[1..close].split(',') {
        if let Some(value) = parse_locanted_pseudo_descriptor(item) {
            if pseudo.replace(value).is_some() {
                return Err(invalid(
                    "P-46.3.2 attached prefix carries more than one attachment-center descriptor",
                ));
            }
        } else {
            ordinary.push(item);
        }
    }
    let (locant, descriptor) = pseudo.ok_or_else(|| {
        invalid("P-46.3.2 attached prefix lacks its locanted lowercase descriptor")
    })?;
    let base = &prefix[(close + 2)..];
    let detached = if ordinary.is_empty() {
        base.to_owned()
    } else {
        format!("({})-{base}", ordinary.join(","))
    };
    Ok((detached, locant, descriptor))
}

fn rebuild_descriptor_prefix(items: &[&str], base: &str) -> String {
    if items.is_empty() {
        base.to_owned()
    } else {
        format!("({})-{base}", items.join(","))
    }
}

fn split_capital_attachment_descriptor(
    prefix: &str,
) -> Result<(String, usize, char, ChemicalGraphV1), NamingFailure> {
    let close = prefix
        .find(")-")
        .ok_or_else(|| invalid("P-46.3.1 attached prefix requires a descriptor block"))?;
    if !prefix.starts_with('(') {
        return Err(invalid(
            "P-46.3.1 attached prefix descriptor block must start with '('",
        ));
    }
    let items = prefix[1..close].split(',').collect::<Vec<_>>();
    let base = &prefix[(close + 2)..];
    let mut matches = Vec::new();
    for (index, item) in items.iter().enumerate() {
        let Some(descriptor) = item.chars().last() else {
            continue;
        };
        if !matches!(descriptor, 'R' | 'S') {
            continue;
        }
        let Ok(locant) = item[..item.len() - descriptor.len_utf8()].parse::<usize>() else {
            continue;
        };
        let retained = items
            .iter()
            .enumerate()
            .filter_map(|(candidate, item)| (candidate != index).then_some(*item))
            .collect::<Vec<_>>();
        let detached = rebuild_descriptor_prefix(&retained, base);
        let Ok(parsed) = parse_stereochemical_name(&detached) else {
            continue;
        };
        if free_valence_locant(&parsed.canonical_name) == Some(locant) {
            matches.push((detached, locant, descriptor, parsed.graph));
        }
    }
    if matches.len() != 1 {
        return Err(invalid(
            "P-46.3.1 requires exactly one R/S descriptor at the free-valence locant",
        ));
    }
    Ok(matches.remove(0))
}

fn free_valence_locant(name: &str) -> Option<usize> {
    let ending = if name.ends_with("ylidene") {
        "ylidene"
    } else if name.ends_with("yl") {
        "yl"
    } else {
        return None;
    };
    let before = name.strip_suffix(ending)?.strip_suffix('-')?;
    let digits = before
        .chars()
        .rev()
        .take_while(|character| character.is_ascii_digit())
        .collect::<String>()
        .chars()
        .rev()
        .collect::<String>();
    (!digits.is_empty()).then(|| digits.parse().ok()).flatten()
}

fn attach_to_trimethylsilane(
    mut fragment: ChemicalGraphV1,
    pseudo_locant: usize,
    pseudo_descriptor: char,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let radical_indices = fragment
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.radical == RadicalState::Doublet).then_some(index))
        .collect::<Vec<_>>();
    if radical_indices.len() != 1 {
        return Err(invalid(
            "P-46.3.2 trimethylsilane attachment requires one monovalent free valence",
        ));
    }
    let attachment = radical_indices[0];
    let attachment_id = fragment.atoms[attachment].id.clone();
    fragment.atoms[attachment].radical = RadicalState::None;

    let silicon_id = "p46-attached-si".to_owned();
    fragment.atoms.push(AtomV1 {
        id: silicon_id.clone(),
        atomic_number: 14,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    fragment.bonds.push(BondV1 {
        id: "p46-attached-bond".into(),
        atoms: [attachment_id.clone(), silicon_id.clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });

    let mut added = vec![silicon_id.clone()];
    for ordinal in 1..=3 {
        let methyl_id = format!("p46-attached-methyl-{ordinal}");
        fragment.atoms.push(AtomV1 {
            id: methyl_id.clone(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 3,
        });
        fragment.bonds.push(BondV1 {
            id: format!("p46-attached-methyl-bond-{ordinal}"),
            atoms: [silicon_id.clone(), methyl_id.clone()],
            kind: BondKind::Single,
            dative_direction: None,
        });
        added.push(methyl_id);
    }
    let component = fragment
        .components
        .iter_mut()
        .find(|component| component.atoms.contains(&attachment_id))
        .ok_or_else(|| invalid("P-46.3.2 fragment attachment atom has no component"))?;
    component.atoms.extend(added);

    // P-46.3.2, PDF p. 426: the free substituent has no descriptor at its
    // attachment atom.  Only after substitution into trimethylsilane gives
    // that atom a fourth ligand is the lowercase `s` descriptor stored.
    fragment.stereo.push(StereoElementV1::Extended {
        id: format!("p46-attached-{pseudo_locant}{pseudo_descriptor}"),
        class: ExtendedStereoClassV1::PseudoasymmetricCenter,
        descriptor: format!("{pseudo_locant}{pseudo_descriptor}"),
        carriers: vec![StereoCarrierV1::Atom(attachment_id)],
    });
    fragment
        .validate()
        .map_err(|message| invalid(format!("invalid P-46.3.2 attached graph: {message}")))?;
    Ok(fragment)
}

fn trimethylsilane_partition(
    graph: &ChemicalGraphV1,
) -> Result<(String, HashSet<String>), NamingFailure> {
    let silicon = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 14)
        .filter_map(|atom| {
            let neighbors = graph
                .bonds
                .iter()
                .filter_map(|bond| {
                    if bond.kind != BondKind::Single {
                        return None;
                    }
                    if bond.atoms[0] == atom.id {
                        Some(bond.atoms[1].clone())
                    } else if bond.atoms[1] == atom.id {
                        Some(bond.atoms[0].clone())
                    } else {
                        None
                    }
                })
                .collect::<Vec<_>>();
            (neighbors.len() == 4).then_some((atom.id.clone(), neighbors))
        })
        .collect::<Vec<_>>();
    if silicon.len() != 1 {
        return Err(unsupported(
            "graph does not contain one tetracoordinate trimethylsilane parent center",
        ));
    }
    let (silicon_id, neighbors) = &silicon[0];
    let atom = |id: &str| graph.atoms.iter().find(|atom| atom.id == id);
    let degree = |id: &str| {
        graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.iter().any(|candidate| candidate == id))
            .count()
    };
    let methyls = neighbors
        .iter()
        .filter(|id| {
            atom(id).is_some_and(|atom| {
                atom.atomic_number == 6
                    && atom.implicit_hydrogens == 3
                    && atom.radical == RadicalState::None
                    && degree(id) == 1
            })
        })
        .cloned()
        .collect::<Vec<_>>();
    if methyls.len() != 3 {
        return Err(unsupported(
            "silicon center is not bonded to exactly three terminal methyl groups",
        ));
    }
    let attachment = neighbors
        .iter()
        .find(|id| !methyls.contains(id))
        .cloned()
        .ok_or_else(|| unsupported("trimethylsilane parent lacks an attached substituent"))?;
    let mut removed = methyls.into_iter().collect::<HashSet<_>>();
    removed.insert(silicon_id.clone());
    Ok((attachment, removed))
}

fn siline_parent_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-31.2.3.2/P-46.3.1 source figure: siline is the six-membered
    // mancude ring with Si at locant 1 and alternating 1,3,5 double bonds.
    // The silicon hydrogen is the one replaced by the P-46 substituent.
    let atoms = (1..=6)
        .map(|locant| AtomV1 {
            id: format!("p46-siline-a{locant}"),
            atomic_number: if locant == 1 { 14 } else { 6 },
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 1,
        })
        .collect::<Vec<_>>();
    let bonds = (1..=6)
        .map(|locant| {
            let next = if locant == 6 { 1 } else { locant + 1 };
            BondV1 {
                id: format!("p46-siline-b{locant}"),
                atoms: [
                    format!("p46-siline-a{locant}"),
                    format!("p46-siline-a{next}"),
                ],
                kind: if locant % 2 == 1 {
                    BondKind::Double
                } else {
                    BondKind::Single
                },
                dative_direction: None,
            }
        })
        .collect::<Vec<_>>();
    let graph = ChemicalGraphV1 {
        schema: crate::graph::CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "p46-siline-component".into(),
            atoms: (1..=6)
                .map(|locant| format!("p46-siline-a{locant}"))
                .collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    graph
        .validate()
        .map_err(|message| invalid(format!("invalid source siline graph: {message}")))?;
    Ok(graph)
}

fn attach_to_siline(
    mut fragment: ChemicalGraphV1,
    descriptor: char,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let radical_indices = fragment
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.radical == RadicalState::Doublet).then_some(index))
        .collect::<Vec<_>>();
    if radical_indices.len() != 1 {
        return Err(invalid(
            "P-46.3.1 siline attachment requires one monovalent free valence",
        ));
    }
    let attachment = radical_indices[0];
    let attachment_id = fragment.atoms[attachment].id.clone();
    fragment.atoms[attachment].radical = RadicalState::None;

    let parent = siline_parent_graph()?;
    let silicon = parent
        .atoms
        .iter()
        .find(|atom| atom.atomic_number == 14)
        .map(|atom| atom.id.clone())
        .ok_or_else(|| invalid("siline parent graph lacks silicon"))?;
    let mut parent_atoms = parent.atoms;
    let silicon_atom = parent_atoms
        .iter_mut()
        .find(|atom| atom.id == silicon)
        .expect("siline silicon was just identified");
    if silicon_atom.implicit_hydrogens == 0 {
        return Err(invalid(
            "siline parent lacks the replaceable hydrogen required by P-46.3.1",
        ));
    }
    silicon_atom.implicit_hydrogens -= 1;
    let added_ids = parent_atoms
        .iter()
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    fragment.atoms.extend(parent_atoms);
    fragment.bonds.extend(parent.bonds);
    fragment.bonds.push(BondV1 {
        id: "p46-siline-attachment-bond".into(),
        atoms: [attachment_id.clone(), silicon],
        kind: BondKind::Single,
        dative_direction: None,
    });
    let component = fragment
        .components
        .iter_mut()
        .find(|component| component.atoms.contains(&attachment_id))
        .ok_or_else(|| invalid("P-46.3.1 fragment attachment atom has no component"))?;
    component.atoms.extend(added_ids);
    p46_add_attachment_rs_descriptor(&mut fragment, &attachment_id, descriptor)?;
    fragment
        .validate()
        .map_err(|message| invalid(format!("invalid P-46.3.1 attached graph: {message}")))?;
    Ok(fragment)
}

fn component_without_bond(
    graph: &ChemicalGraphV1,
    start: &str,
    excluded_bond: &str,
) -> HashSet<String> {
    let mut seen = HashSet::new();
    let mut queue = VecDeque::from([start.to_owned()]);
    while let Some(atom) = queue.pop_front() {
        if !seen.insert(atom.clone()) {
            continue;
        }
        for bond in &graph.bonds {
            if bond.id == excluded_bond {
                continue;
            }
            let next = if bond.atoms[0] == atom {
                Some(&bond.atoms[1])
            } else if bond.atoms[1] == atom {
                Some(&bond.atoms[0])
            } else {
                None
            };
            if let Some(next) = next
                && !seen.contains(next)
            {
                queue.push_back(next.clone());
            }
        }
    }
    seen
}

fn induced_graph(graph: &ChemicalGraphV1, atom_ids: &HashSet<String>) -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: graph.schema.clone(),
        atoms: graph
            .atoms
            .iter()
            .filter(|atom| atom_ids.contains(&atom.id))
            .cloned()
            .collect(),
        bonds: graph
            .bonds
            .iter()
            .filter(|bond| atom_ids.contains(&bond.atoms[0]) && atom_ids.contains(&bond.atoms[1]))
            .cloned()
            .collect(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "p46-induced".into(),
            atoms: atom_ids.iter().cloned().collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

fn siline_partition(graph: &ChemicalGraphV1) -> Result<(String, HashSet<String>), NamingFailure> {
    let expected = siline_parent_graph()?;
    let silicon_ids = graph
        .atoms
        .iter()
        .filter_map(|atom| (atom.atomic_number == 14).then_some(atom.id.as_str()))
        .collect::<Vec<_>>();
    let mut matches = Vec::new();
    for silicon in silicon_ids {
        for bond in graph.bonds.iter().filter(|bond| {
            bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == silicon)
        }) {
            let parent_atoms = component_without_bond(graph, silicon, &bond.id);
            if parent_atoms.len() != 6 {
                continue;
            }
            let mut candidate = induced_graph(graph, &parent_atoms);
            let Some(candidate_silicon) =
                candidate.atoms.iter_mut().find(|atom| atom.id == silicon)
            else {
                continue;
            };
            candidate_silicon.implicit_hydrogens += 1;
            if candidate.is_isomorphic_to(&expected).map_err(invalid)? {
                let attachment = if bond.atoms[0] == silicon {
                    bond.atoms[1].clone()
                } else {
                    bond.atoms[0].clone()
                };
                matches.push((attachment, parent_atoms));
            }
        }
    }
    if matches.len() != 1 {
        return Err(unsupported(
            "graph does not contain one siline parent attached through its replaceable silicon hydrogen",
        ));
    }
    Ok(matches.remove(0))
}

fn detached_siline_fragment(
    graph: &ChemicalGraphV1,
) -> Result<(ChemicalGraphV1, String), NamingFailure> {
    let (attachment, removed) = siline_partition(graph)?;
    let descriptor = p46_rs_descriptor_for_center(graph, &attachment)?.to_owned();
    let mut fragment = graph.clone();
    fragment.atoms.retain(|atom| !removed.contains(&atom.id));
    fragment
        .bonds
        .retain(|bond| !removed.contains(&bond.atoms[0]) && !removed.contains(&bond.atoms[1]));
    fragment.stereo.retain(|stereo| {
        !matches!(
            stereo,
            StereoElementV1::Tetrahedral { center, .. } if center == &attachment
        )
    });
    for component in &mut fragment.components {
        component.atoms.retain(|atom| !removed.contains(atom));
    }
    fragment
        .components
        .retain(|component| !component.atoms.is_empty());
    let atom = fragment
        .atoms
        .iter_mut()
        .find(|atom| atom.id == attachment)
        .ok_or_else(|| invalid("P-46.3.1 detached attachment atom is missing"))?;
    atom.radical = RadicalState::Doublet;
    fragment
        .validate()
        .map_err(|message| invalid(format!("invalid detached P-46.3.1 fragment: {message}")))?;
    Ok((fragment, descriptor))
}

fn insert_locanted_descriptor(
    prefix: &str,
    locant: usize,
    descriptor: &str,
) -> Result<String, NamingFailure> {
    let item = format!("{locant}{descriptor}");
    let (mut items, base) = if prefix.starts_with('(') {
        let close = prefix
            .find(")-")
            .ok_or_else(|| invalid("malformed stereochemical prefix from P-46.3.1 base naming"))?;
        (
            prefix[1..close]
                .split(',')
                .map(str::to_owned)
                .collect::<Vec<_>>(),
            &prefix[(close + 2)..],
        )
    } else {
        (Vec::new(), prefix)
    };
    items.push(item);
    items.sort_by_key(|item| {
        item.chars()
            .take_while(|character| character.is_ascii_digit())
            .collect::<String>()
            .parse::<usize>()
            .unwrap_or(usize::MAX)
    });
    Ok(format!("({})-{base}", items.join(",")))
}

fn detached_fragment(graph: &ChemicalGraphV1) -> Result<ChemicalGraphV1, NamingFailure> {
    let (attachment, removed) = trimethylsilane_partition(graph)?;
    let mut fragment = graph.clone();
    fragment.atoms.retain(|atom| !removed.contains(&atom.id));
    fragment
        .bonds
        .retain(|bond| !removed.contains(&bond.atoms[0]) && !removed.contains(&bond.atoms[1]));
    for component in &mut fragment.components {
        component.atoms.retain(|atom| !removed.contains(atom));
    }
    fragment
        .components
        .retain(|component| !component.atoms.is_empty());
    let atom = fragment
        .atoms
        .iter_mut()
        .find(|atom| atom.id == attachment)
        .ok_or_else(|| invalid("P-46.3.2 detached attachment atom is missing"))?;
    atom.radical = RadicalState::Doublet;
    fragment
        .validate()
        .map_err(|message| invalid(format!("invalid detached P-46.3.2 fragment: {message}")))?;
    Ok(fragment)
}

pub(crate) fn name_p46_attached_trimethylsilane(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let fragment = detached_fragment(graph)?;
    let pseudo = graph
        .stereo
        .iter()
        .filter_map(|stereo| match stereo {
            StereoElementV1::Extended {
                class: ExtendedStereoClassV1::PseudoasymmetricCenter,
                descriptor,
                carriers,
                ..
            } if carriers.len() == 1
                && matches!(&carriers[0], StereoCarrierV1::Atom(_))
                && parse_locanted_pseudo_descriptor(descriptor).is_some() =>
            {
                Some(descriptor.as_str())
            }
            _ => None,
        })
        .collect::<Vec<_>>();
    if pseudo.len() != 1 {
        return Err(unsupported(
            "attached graph lacks one locanted lowercase attachment-center descriptor",
        ));
    }
    let prefix = name_stereochemical_compound(&fragment)?;
    if !prefix.name.ends_with("yl") {
        return Err(unsupported(
            "detached P-46.3.2 component is not a monovalent substituent prefix",
        ));
    }
    let mut route_decisions = decisions();
    route_decisions.extend(prefix.decisions);
    Ok(NamingResult {
        name: format!("[{}]trimethylsilane", prefix.name),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: route_decisions,
        warnings: Vec::new(),
    })
}

pub(crate) fn parse_p46_attached_trimethylsilane(
    name: &str,
) -> Result<NameParseResult, NamingFailure> {
    let prefix = name
        .strip_prefix('[')
        .and_then(|rest| rest.strip_suffix(P46_TRIMETHYLSILANE_ENDING))
        .ok_or_else(|| unsupported(name))?;
    let (detached_name, pseudo_locant, pseudo_descriptor) = split_attachment_descriptor(prefix)?;
    let parsed = parse_stereochemical_name(&detached_name)?;
    if free_valence_locant(&parsed.canonical_name) != Some(pseudo_locant) {
        return Err(invalid(
            "P-46.3.2 lowercase descriptor must cite the free-valence atom",
        ));
    }
    let graph = attach_to_trimethylsilane(parsed.graph, pseudo_locant, pseudo_descriptor)?;
    let canonical = name_p46_attached_trimethylsilane(&graph)?;
    if canonical.name != name {
        return Err(invalid(format!(
            "noncanonical P-46.3.2 attached name; preferred form is `{}`",
            canonical.name
        )));
    }
    Ok(NameParseResult {
        graph,
        canonical_name: canonical.name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: canonical.decisions,
        warnings: Vec::new(),
    })
}

pub(crate) fn name_p46_attached_siline(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let (fragment, attachment_descriptor) = detached_siline_fragment(graph)?;
    let base = if fragment.stereo.is_empty() {
        name_p29_acyclic_prefix(&fragment)?
    } else {
        name_stereochemical_compound(&fragment)?
    };
    let locant = free_valence_locant(&base.name)
        .ok_or_else(|| unsupported("detached siline substituent lacks a locanted free valence"))?;
    let prefix = insert_locanted_descriptor(&base.name, locant, &attachment_descriptor)?;
    let mut route_decisions = siline_decisions();
    route_decisions.extend(base.decisions);
    Ok(NamingResult {
        name: format!("[{prefix}]siline"),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: route_decisions,
        warnings: Vec::new(),
    })
}

pub(crate) fn parse_p46_attached_siline(name: &str) -> Result<NameParseResult, NamingFailure> {
    let prefix = name
        .strip_prefix('[')
        .and_then(|rest| rest.strip_suffix(P46_SILINE_ENDING))
        .ok_or_else(|| unsupported(name))?;
    let (_detached_name, _locant, descriptor, graph) = split_capital_attachment_descriptor(prefix)?;
    let graph = attach_to_siline(graph, descriptor)?;
    let canonical = name_p46_attached_siline(&graph)?;
    if canonical.name != name {
        return Err(invalid(format!(
            "noncanonical P-46.3.1 attached name; preferred form is `{}`",
            canonical.name
        )));
    }
    Ok(NameParseResult {
        graph,
        canonical_name: canonical.name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: canonical.decisions,
        warnings: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn p46_3_1_source_pin_roundtrips_in_route() {
        let name = "[(2Z,4R,5E)-4-methylhepta-2,5-dien-4-yl]siline";
        let parsed = parse_p46_attached_siline(name).unwrap();
        assert_eq!(name_p46_attached_siline(&parsed.graph).unwrap().name, name);
    }
}
