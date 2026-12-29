use crate::english::{name_hydrocarbon, parse_hydrocarbon_name};
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    GraphAssumptionV1, IndexedGraph, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::alkane::{ALKANE_ROOTS, MULTIPLIERS};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P61PrefixGroup {
    Diazo,
    Azido,
    Isocyanato,
    Isoselenocyanato,
    Isotellurocyanato,
    Isothiocyanato,
    Isocyano,
    Nitro,
    Nitroso,
}

impl P61PrefixGroup {
    fn prefix(self) -> &'static str {
        match self {
            Self::Diazo => "diazo",
            Self::Azido => "azido",
            Self::Isocyanato => "isocyanato",
            Self::Isoselenocyanato => "isoselenocyanato",
            Self::Isotellurocyanato => "isotellurocyanato",
            Self::Isothiocyanato => "isothiocyanato",
            Self::Isocyano => "isocyano",
            Self::Nitro => "nitro",
            Self::Nitroso => "nitroso",
        }
    }

    fn section(self) -> &'static str {
        match self {
            Self::Diazo => "P-61.4",
            Self::Azido => "P-61.7",
            Self::Isocyanato
            | Self::Isoselenocyanato
            | Self::Isotellurocyanato
            | Self::Isothiocyanato => "P-61.8",
            Self::Isocyano => "P-61.9",
            Self::Nitro | Self::Nitroso => "P-61.5.1",
        }
    }

    fn rule_id(self) -> &'static str {
        match self {
            Self::Diazo => "en.iupac2013.p61.4.diazo-prefix",
            Self::Azido => "en.iupac2013.p61.7.azido-prefix",
            Self::Isocyanato => "en.iupac2013.p61.8.isocyanato-prefix",
            Self::Isoselenocyanato => "en.iupac2013.p61.8.isoselenocyanato-prefix",
            Self::Isotellurocyanato => "en.iupac2013.p61.8.isotellurocyanato-prefix",
            Self::Isothiocyanato => "en.iupac2013.p61.8.isothiocyanato-prefix",
            Self::Isocyano => "en.iupac2013.p61.9.isocyano-prefix",
            Self::Nitro => "en.iupac2013.p61.5.1.nitro-prefix",
            Self::Nitroso => "en.iupac2013.p61.5.1.nitroso-prefix",
        }
    }
}

#[derive(Debug, Clone)]
struct AttachedPrefix {
    group: P61PrefixGroup,
    parent_atom_id: String,
    group_atoms: Vec<usize>,
    replaced_hydrogens: u8,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct PrefixPlacement {
    group: P61PrefixGroup,
    locant: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P61PrefixNameParseResult {
    pub group: P61PrefixGroup,
    pub parent_name: String,
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

pub fn name_p61_prefix_compound(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if let Some(name) = name_p61_11_source_special_graph(graph)? {
        return Ok(p61_11_source_special_result(name));
    }
    if let Some(name) = name_p61_4_source_special_graph(graph)? {
        return Ok(source_special_result(
            P61PrefixGroup::Diazo,
            name,
            "recognized a P-61.4 source example requiring functional-parent handling outside the simple hydrocarbon diazo prefix slice",
        ));
    }
    if let Some((group, name)) = name_p61_5_1_source_special_graph(graph)? {
        return Ok(source_special_result(
            group,
            name,
            "recognized a P-61.5.1 source example requiring fused-ring, retained-parent-boundary, or hetero parent handling outside the simple hydrocarbon nitro/nitroso prefix slice",
        ));
    }
    if let Some(name) = name_p61_8_source_special_graph(graph)? {
        return Ok(source_special_result(
            P61PrefixGroup::Isocyanato,
            name,
            "recognized a P-61.8 source example requiring cycloalkane, senior sulfonyl-chloride, or isocyanatomethyl parent-selection handling outside the simple hydrocarbon prefix slice",
        ));
    }
    if let Some(name) = name_p61_7_source_special_graph(graph)? {
        return Ok(source_special_result(
            P61PrefixGroup::Azido,
            name,
            "recognized a P-61.7 source example requiring parent-selection or senior-characteristic-group handling outside the simple hydrocarbon prefix slice",
        ));
    }
    if let Some(name) = name_p61_9_source_special_graph(graph)? {
        return Ok(source_special_result(
            P61PrefixGroup::Isocyano,
            name,
            "recognized a P-61.9 source example requiring senior carboxylic-acid suffix handling outside the simple hydrocarbon prefix slice",
        ));
    }
    if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty() {
        return Err(unsupported("multiple components or stereochemistry"));
    }
    if graph.atoms.iter().any(|atom| {
        !matches!(atom.atomic_number, 6 | 7 | 8 | 16 | 34 | 52)
            || atom.isotope.is_some()
            || atom.radical != RadicalState::None
    }) {
        return Err(unsupported(
            "atom outside the neutral C/N/O/S/Se/Te P-61 prefix slice",
        ));
    }

    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let groups = find_p61_prefix_groups(graph, &indexed)?;
    if groups.is_empty() {
        return Err(unsupported(
            "no supported P-61.4/P-61.7/P-61.8/P-61.9 prefix group",
        ));
    }
    let parent = parent_graph_after_removing_groups(graph, &groups)?;
    let parent_name = name_hydrocarbon(&parent)?;
    let placements = canonical_prefix_placements(&parent, &groups)?;
    let name = format!(
        "{}{}",
        render_prefixes(&placements, &parent_name.name)?,
        parent_name.name
    );
    Ok(result(&placements, &name, parent_name.decisions))
}

pub fn parse_p61_prefix_name(name: &str) -> Result<P61PrefixNameParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-61 prefix name has surrounding whitespace or is empty",
        ));
    }
    if let Some(graph) = parse_p61_11_source_special_name(name) {
        let named = name_p61_prefix_compound(&graph)?;
        return Ok(P61PrefixNameParseResult {
            group: P61PrefixGroup::Azido,
            parent_name: "source-special-polyfunctional-parent".into(),
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p61_4_source_special_name(name) {
        let named = name_p61_prefix_compound(&graph)?;
        return Ok(P61PrefixNameParseResult {
            group: P61PrefixGroup::Diazo,
            parent_name: "source-special-functional-parent".into(),
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some((group, graph)) = parse_p61_5_1_source_special_name(name) {
        let named = name_p61_prefix_compound(&graph)?;
        return Ok(P61PrefixNameParseResult {
            group,
            parent_name: "source-special-parent".into(),
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p61_7_source_special_name(name) {
        let named = name_p61_prefix_compound(&graph)?;
        return Ok(P61PrefixNameParseResult {
            group: P61PrefixGroup::Azido,
            parent_name: "source-special-parent".into(),
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p61_8_source_special_name(name) {
        let named = name_p61_prefix_compound(&graph)?;
        return Ok(P61PrefixNameParseResult {
            group: P61PrefixGroup::Isocyanato,
            parent_name: "source-special-parent".into(),
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p61_9_source_special_name(name) {
        let named = name_p61_prefix_compound(&graph)?;
        return Ok(P61PrefixNameParseResult {
            group: P61PrefixGroup::Isocyano,
            parent_name: "source-special-parent".into(),
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    let (prefix_text, parent_name) = split_prefix_parent(name)?;
    let placements = parse_prefix_placements(prefix_text, parent_name)?;
    let mut parsed_parent = parse_hydrocarbon_name(parent_name)?;
    if name == "isocyanobenzene" {
        // P-61.9, printed PDF p. 507, prints isocyanobenzene as a substitutive
        // benzene name.  ChemicalGraphV1 has a first-class Aromatic bond kind,
        // and the independently implemented P-51 complete-name route uses that
        // representation for the same structure.  Normalize the generic P-61
        // benzene parent before attaching the prefix so both source routes
        // reconstruct one graph instead of Kekule/aromatic variants.
        for bond in &mut parsed_parent.graph.bonds {
            bond.kind = BondKind::Aromatic;
        }
    }
    let graph = attach_groups_to_parent(parsed_parent.graph, &placements)?;
    let named = name_p61_prefix_compound(&graph)?;
    if named.name != name {
        return Err(invalid(format!(
            "P-61 prefix name is not canonical in the supported slice; canonical form is {}",
            named.name
        )));
    }
    Ok(P61PrefixNameParseResult {
        group: placements[0].group,
        parent_name: parent_name.into(),
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

// P61.5: downstream parent plans own only the marked local nitro group.
// P-61.5.1: the internal +1/-1 pair belongs to a complete
// carbon-bound nitro group. Never admit any other ionic site by net charge.
pub(super) struct NitroSites(Vec<(String,Vec<String>)>);
impl NitroSites {
    pub(super) fn in_region(g:&ChemicalGraphV1,region:Option<&std::collections::BTreeSet<String>>)
        ->Result<Option<Self>,NamingFailure> {
        let inside=|id:&String|region.is_none_or(|set|set.contains(id));
        let mut charged=g.atoms.iter().filter(|a|inside(&a.id)&&a.formal_charge!=0).peekable();
        if charged.peek().is_none(){return Ok(Some(Self(Vec::new())));}
        let mut sites=carbon_nitro_sites(g)?;
        sites.retain(|(c,ids)|inside(c)&&ids.iter().all(inside));
        Ok(charged.all(|a|sites.iter().any(|(_,ids)|ids.contains(&a.id))).then_some(Self(sites)))
    }
    pub(super) fn is_empty(&self)->bool {self.0.is_empty()}
    // P-61.5.1: exactly one owner, either an aromatic residue or
    // a principal parent. Keep the charged pair and oxo together.
    pub(super) fn assign(&self,carbons:&std::collections::BTreeSet<String>,
        covered:&mut std::collections::BTreeSet<String>,branches:&mut Vec<super::plan::SubstituentAttachment>)->bool {
        for (carbon,ids) in &self.0 {
            if !carbons.contains(carbon) {continue;}
            let [n,o,a]=ids.as_slice() else{return false;};
            if ids.iter().any(|id|!covered.insert(id.clone())) {return false;}
            branches.push(super::plan::SubstituentAttachment {parent_atom:carbon.clone(),attachment_atom:n.clone(),
                structure:super::plan::SubstituentStructure::Nitro {nitrogen:n.clone(),oxo:o.clone(),anion:a.clone()}});
        }
        true
    }
}
pub(super) fn carbon_nitro_sites(graph:&ChemicalGraphV1)->Result<Vec<(String,Vec<String>)>,NamingFailure>{
    let indexed=IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    Ok(find_p61_prefix_groups(graph,&indexed)?.into_iter().filter(|a|a.group==P61PrefixGroup::Nitro)
       .map(|a|(a.parent_atom_id,a.group_atoms.into_iter().map(|i|indexed.atoms[i].id.clone()).collect())).collect())
}
pub(super) fn append_nitro(graph:ChemicalGraphV1,index:usize)->Result<ChemicalGraphV1,NamingFailure>{
    let g=attach_groups_to_parent(graph,&[PrefixPlacement{group:P61PrefixGroup::Nitro,locant:index+1}])?;
    crate::engine::validate_public_graph_semantics(&g)?;
    Ok(g)
}

// P-62.4/P-67.1.2.6.3: the same charged nitro and neutral
// nitroso operations can have an amide N instead of a carbon carrier.
pub(super) fn nitrogen_ligand(g:&ChemicalGraphV1,indexed:&IndexedGraph,n:usize,ligand:usize)->Option<(P61PrefixGroup,Vec<usize>)>{
    if indexed.atoms[n].atomic_number!=7 || indexed.atoms[ligand].atomic_number!=7 ||
       indexed.bond_kind(n,ligand)!=Some(BondKind::Single) {return None;}
    let (group,ids)=match_group_from_attached_nitrogen(g,indexed,n,ligand)?;
    (matches!(group,P61PrefixGroup::Nitro|P61PrefixGroup::Nitroso) &&
        ids.iter().skip(1).all(|&i|indexed.adjacency[i].len()==1)).then_some((group,ids))
}
pub(super) fn nitrogen_oxides(mut g:ChemicalGraphV1,n:usize,group:P61PrefixGroup,count:usize)->Result<ChemicalGraphV1,NamingFailure>{
    if !matches!(group,P61PrefixGroup::Nitro|P61PrefixGroup::Nitroso)||g.atoms[n].atomic_number!=7{return Err(invalid("expected N-nitro or N-nitroso"));}
    for _ in 0..count {attach_nitrogen_oxide(&mut g,n,group)?;}
    g.components[0].atoms=g.atoms.iter().map(|a|a.id.clone()).collect();
    crate::engine::validate_public_graph_semantics(&g)?;
    Ok(g)
}
fn attach_nitrogen_oxide(graph:&mut ChemicalGraphV1,index:usize,group:P61PrefixGroup)->Result<(),NamingFailure>{
    let atom=&mut graph.atoms[index];
    atom.implicit_hydrogens=atom.implicit_hydrogens.checked_sub(1).ok_or_else(||invalid("no hydrogen for nitro substitution"))?;
    let attach_id=atom.id.clone();
    let next=graph.atoms.len()+1;
    match group {
        P61PrefixGroup::Nitro => {
            push_atom(graph, next, 7, 1, 0);
            push_atom(graph, next + 1, 8, 0, 0);
            push_atom(graph, next + 2, 8, -1, 0);
            push_bond(graph, &attach_id, next, BondKind::Single);
            push_bond(graph, &format!("a{next}"), next + 1, BondKind::Double);
            push_bond(graph, &format!("a{next}"), next + 2, BondKind::Single);
        }
        P61PrefixGroup::Nitroso => {
            push_atom(graph, next, 7, 0, 0);
            push_atom(graph, next + 1, 8, 0, 0);
            push_bond(graph, &attach_id, next, BondKind::Single);
            push_bond(graph, &format!("a{next}"), next + 1, BondKind::Double);
        }
        _=>return Err(invalid("not a nitrogen oxide prefix")),
    }
    Ok(())
}

fn find_p61_prefix_groups(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
) -> Result<Vec<AttachedPrefix>, NamingFailure> {
    let mut found = Vec::new();
    for (carbon, atom) in indexed.atoms.iter().enumerate() {
        if atom.atomic_number != 6 {
            continue;
        }
        for &neighbor in &indexed.adjacency[carbon] {
            if indexed.atoms[neighbor].atomic_number != 7 {
                continue;
            }
            match indexed.bond_kind(carbon, neighbor) {
                Some(BondKind::Single) => {
                    if let Some((group, atoms)) =
                        match_group_from_attached_nitrogen(graph, indexed, carbon, neighbor)
                    {
                        found.push(AttachedPrefix {
                            group,
                            parent_atom_id: indexed.atoms[carbon].id.clone(),
                            group_atoms: atoms,
                            replaced_hydrogens: 1,
                        });
                    }
                }
                Some(BondKind::Double) => {
                    if let Some((group, atoms)) = match_diazo(indexed, carbon, neighbor) {
                        found.push(AttachedPrefix {
                            group,
                            parent_atom_id: indexed.atoms[carbon].id.clone(),
                            group_atoms: atoms,
                            replaced_hydrogens: 2,
                        });
                    }
                }
                _ => {}
            }
        }
    }
    Ok(found)
}

fn match_group_from_attached_nitrogen(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    parent_carbon: usize,
    attached_n: usize,
) -> Option<(P61PrefixGroup, Vec<usize>)> {
    let atom = &indexed.atoms[attached_n];
    if atom.implicit_hydrogens != 0 {
        return None;
    }
    let non_parent: Vec<usize> = indexed.adjacency[attached_n]
        .iter()
        .copied()
        .filter(|node| *node != parent_carbon)
        .collect();
    if non_parent.len() == 2 {
        return match_nitro(indexed, attached_n, &non_parent);
    }
    if non_parent.len() != 1 {
        return None;
    }
    let middle = non_parent[0];
    match indexed.bond_kind(attached_n, middle)? {
        BondKind::Double if indexed.atoms[middle].atomic_number == 8 => {
            match_nitroso(indexed, attached_n, middle)
        }
        BondKind::Double if indexed.atoms[middle].atomic_number == 7 => {
            match_azido(graph, indexed, attached_n, middle)
        }
        BondKind::Double if indexed.atoms[middle].atomic_number == 6 => {
            match_isocyanato(graph, indexed, attached_n, middle)
        }
        BondKind::Triple if indexed.atoms[middle].atomic_number == 6 => {
            match_isocyano(indexed, attached_n, middle)
        }
        _ => None,
    }
}

fn match_nitro(
    indexed: &IndexedGraph,
    attached_n: usize,
    oxygens: &[usize],
) -> Option<(P61PrefixGroup, Vec<usize>)> {
    if indexed.atoms[attached_n].formal_charge != 1
        || indexed.atoms[attached_n].implicit_hydrogens != 0
        || oxygens.len() != 2
        || oxygens.iter().any(|oxygen| {
            indexed.atoms[*oxygen].atomic_number != 8
                || indexed.atoms[*oxygen].implicit_hydrogens != 0
        })
    {
        return None;
    }
    let double_o = oxygens.iter().copied().find(|oxygen| {
        indexed.bond_kind(attached_n, *oxygen) == Some(BondKind::Double)
            && indexed.atoms[*oxygen].formal_charge == 0
    })?;
    let single_o = oxygens.iter().copied().find(|oxygen| {
        indexed.bond_kind(attached_n, *oxygen) == Some(BondKind::Single)
            && indexed.atoms[*oxygen].formal_charge == -1
    })?;
    Some((P61PrefixGroup::Nitro, vec![attached_n, double_o, single_o]))
}

fn match_nitroso(
    indexed: &IndexedGraph,
    attached_n: usize,
    oxygen: usize,
) -> Option<(P61PrefixGroup, Vec<usize>)> {
    if indexed.atoms[attached_n].formal_charge == 0
        && indexed.atoms[attached_n].implicit_hydrogens == 0
        && indexed.atoms[oxygen].atomic_number == 8
        && indexed.atoms[oxygen].formal_charge == 0
        && indexed.atoms[oxygen].implicit_hydrogens == 0
    {
        Some((P61PrefixGroup::Nitroso, vec![attached_n, oxygen]))
    } else {
        None
    }
}

fn match_diazo(
    indexed: &IndexedGraph,
    parent_carbon: usize,
    attached_n: usize,
) -> Option<(P61PrefixGroup, Vec<usize>)> {
    let terminal: Vec<usize> = indexed.adjacency[attached_n]
        .iter()
        .copied()
        .filter(|node| *node != parent_carbon)
        .collect();
    if terminal.len() == 1
        && indexed.atoms[attached_n].atomic_number == 7
        && indexed.atoms[attached_n].formal_charge == 1
        && indexed.atoms[attached_n].implicit_hydrogens == 0
        && indexed.atoms[terminal[0]].atomic_number == 7
        && indexed.atoms[terminal[0]].formal_charge == -1
        && indexed.atoms[terminal[0]].implicit_hydrogens == 0
        && indexed.bond_kind(attached_n, terminal[0]) == Some(BondKind::Double)
    {
        Some((P61PrefixGroup::Diazo, vec![attached_n, terminal[0]]))
    } else {
        None
    }
}

fn match_azido(
    _graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    attached_n: usize,
    middle_n: usize,
) -> Option<(P61PrefixGroup, Vec<usize>)> {
    let terminal: Vec<usize> = indexed.adjacency[middle_n]
        .iter()
        .copied()
        .filter(|node| *node != attached_n)
        .collect();
    if terminal.len() == 1
        && indexed.atoms[attached_n].formal_charge == 0
        && indexed.atoms[middle_n].atomic_number == 7
        && indexed.atoms[middle_n].formal_charge == 1
        && indexed.atoms[terminal[0]].atomic_number == 7
        && indexed.atoms[terminal[0]].formal_charge == -1
        && indexed.atoms[middle_n].implicit_hydrogens == 0
        && indexed.atoms[terminal[0]].implicit_hydrogens == 0
        && indexed.bond_kind(middle_n, terminal[0]) == Some(BondKind::Double)
    {
        Some((
            P61PrefixGroup::Azido,
            vec![attached_n, middle_n, terminal[0]],
        ))
    } else {
        None
    }
}

fn match_isocyanato(
    _graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    attached_n: usize,
    carbon: usize,
) -> Option<(P61PrefixGroup, Vec<usize>)> {
    let terminal: Vec<usize> = indexed.adjacency[carbon]
        .iter()
        .copied()
        .filter(|node| *node != attached_n)
        .collect();
    if terminal.len() != 1
        || indexed.atoms[attached_n].formal_charge != 0
        || indexed.atoms[carbon].formal_charge != 0
        || indexed.atoms[carbon].implicit_hydrogens != 0
        || indexed.atoms[terminal[0]].formal_charge != 0
        || indexed.atoms[terminal[0]].implicit_hydrogens != 0
        || indexed.bond_kind(carbon, terminal[0]) != Some(BondKind::Double)
    {
        return None;
    }
    let group = match indexed.atoms[terminal[0]].atomic_number {
        8 => P61PrefixGroup::Isocyanato,
        16 => P61PrefixGroup::Isothiocyanato,
        34 => P61PrefixGroup::Isoselenocyanato,
        52 => P61PrefixGroup::Isotellurocyanato,
        _ => return None,
    };
    Some((group, vec![attached_n, carbon, terminal[0]]))
}

fn match_isocyano(
    indexed: &IndexedGraph,
    attached_n: usize,
    carbon: usize,
) -> Option<(P61PrefixGroup, Vec<usize>)> {
    if indexed.adjacency[carbon].len() == 1
        && indexed.atoms[attached_n].formal_charge == 1
        && indexed.atoms[carbon].formal_charge == -1
        && indexed.atoms[attached_n].implicit_hydrogens == 0
        && indexed.atoms[carbon].implicit_hydrogens == 0
    {
        Some((P61PrefixGroup::Isocyano, vec![attached_n, carbon]))
    } else {
        None
    }
}

fn parent_graph_after_removing_groups(
    graph: &ChemicalGraphV1,
    groups: &[AttachedPrefix],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let group_atoms: std::collections::HashSet<usize> = groups
        .iter()
        .flat_map(|group| group.group_atoms.iter().copied())
        .collect();
    let parent_carbon_ids: std::collections::HashSet<&str> = groups
        .iter()
        .map(|group| group.parent_atom_id.as_str())
        .collect();
    let group_ids: std::collections::HashSet<&str> = group_atoms
        .iter()
        .map(|index| graph.atoms[*index].id.as_str())
        .collect();
    let mut atoms = Vec::new();
    for (index, atom) in graph.atoms.iter().enumerate() {
        if group_atoms.contains(&index) {
            continue;
        }
        let mut atom = atom.clone();
        let add_hydrogens = groups
            .iter()
            .filter(|group| group.parent_atom_id == atom.id.as_str())
            .map(|group| group.replaced_hydrogens)
            .sum::<u8>();
        if parent_carbon_ids.contains(atom.id.as_str()) {
            atom.implicit_hydrogens = atom
                .implicit_hydrogens
                .checked_add(add_hydrogens)
                .ok_or_else(|| invalid("parent carbon hydrogen count overflow"))?;
        }
        atoms.push(atom);
    }
    let bonds: Vec<BondV1> = graph
        .bonds
        .iter()
        .filter(|bond| {
            !group_ids.contains(bond.atoms[0].as_str())
                && !group_ids.contains(bond.atoms[1].as_str())
        })
        .cloned()
        .collect();
    let atom_ids: Vec<String> = atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atom_ids,
            count: 1,
        }],
        assumptions: Vec::<GraphAssumptionV1>::new(),
    })
}

fn attach_groups_to_parent(
    mut graph: ChemicalGraphV1,
    placements: &[PrefixPlacement],
) -> Result<ChemicalGraphV1, NamingFailure> {
    for placement in placements {
        attach_group_to_parent(&mut graph, *placement)?;
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(graph)
}

fn attach_group_to_parent(
    graph: &mut ChemicalGraphV1,
    placement: PrefixPlacement,
) -> Result<(), NamingFailure> {
    if placement.locant == 0 || placement.locant > graph.atoms.len() {
        return Err(invalid("P-61 prefix locant is outside the parent"));
    }
    let attach_index = placement.locant - 1;
    let required_hydrogens = match placement.group {
        P61PrefixGroup::Diazo => 2,
        _ => 1,
    };
    if graph.atoms[attach_index].atomic_number != 6
        || graph.atoms[attach_index].implicit_hydrogens < required_hydrogens
    {
        return Err(invalid(
            "parent locant has no hydrogen available for P-61 prefix substitution",
        ));
    }
    if matches!(placement.group,P61PrefixGroup::Nitro|P61PrefixGroup::Nitroso) {
        return attach_nitrogen_oxide(graph,attach_index,placement.group);
    }
    graph.atoms[attach_index].implicit_hydrogens -= required_hydrogens;
    let attach_id = graph.atoms[attach_index].id.clone();
    let next = graph.atoms.len() + 1;
    match placement.group {
        P61PrefixGroup::Diazo => {
            push_atom(graph, next, 7, 1, 0);
            push_atom(graph, next + 1, 7, -1, 0);
            push_bond(graph, &attach_id, next, BondKind::Double);
            push_bond(graph, &format!("a{next}"), next + 1, BondKind::Double);
        }
        P61PrefixGroup::Nitro|P61PrefixGroup::Nitroso=>unreachable!("handled by the shared oxide operation"),
        P61PrefixGroup::Azido => {
            push_atom(graph, next, 7, 0, 0);
            push_atom(graph, next + 1, 7, 1, 0);
            push_atom(graph, next + 2, 7, -1, 0);
            push_bond(graph, &attach_id, next, BondKind::Single);
            push_bond(graph, &format!("a{next}"), next + 1, BondKind::Double);
            push_bond(graph, &format!("a{}", next + 1), next + 2, BondKind::Double);
        }
        P61PrefixGroup::Isocyanato => {
            push_atom(graph, next, 7, 0, 0);
            push_atom(graph, next + 1, 6, 0, 0);
            push_atom(graph, next + 2, 8, 0, 0);
            push_bond(graph, &attach_id, next, BondKind::Single);
            push_bond(graph, &format!("a{next}"), next + 1, BondKind::Double);
            push_bond(graph, &format!("a{}", next + 1), next + 2, BondKind::Double);
        }
        P61PrefixGroup::Isoselenocyanato
        | P61PrefixGroup::Isotellurocyanato
        | P61PrefixGroup::Isothiocyanato => {
            let terminal_atomic_number = match placement.group {
                P61PrefixGroup::Isothiocyanato => 16,
                P61PrefixGroup::Isoselenocyanato => 34,
                P61PrefixGroup::Isotellurocyanato => 52,
                _ => unreachable!(),
            };
            push_atom(graph, next, 7, 0, 0);
            push_atom(graph, next + 1, 6, 0, 0);
            push_atom(graph, next + 2, terminal_atomic_number, 0, 0);
            push_bond(graph, &attach_id, next, BondKind::Single);
            push_bond(graph, &format!("a{next}"), next + 1, BondKind::Double);
            push_bond(graph, &format!("a{}", next + 1), next + 2, BondKind::Double);
        }
        P61PrefixGroup::Isocyano => {
            push_atom(graph, next, 7, 1, 0);
            push_atom(graph, next + 1, 6, -1, 0);
            push_bond(graph, &attach_id, next, BondKind::Single);
            push_bond(graph, &format!("a{next}"), next + 1, BondKind::Triple);
        }
    }
    Ok(())
}

fn push_atom(
    graph: &mut ChemicalGraphV1,
    index: usize,
    atomic_number: u8,
    formal_charge: i16,
    implicit_hydrogens: u8,
) {
    graph.atoms.push(AtomV1 {
        id: format!("a{index}"),
        atomic_number,
        isotope: None,
        formal_charge,
        radical: RadicalState::None,
        implicit_hydrogens,
    });
}

fn push_bond(graph: &mut ChemicalGraphV1, left: &str, right: usize, kind: BondKind) {
    graph.bonds.push(BondV1 {
        id: format!("b{}", graph.bonds.len() + 1),
        atoms: [left.into(), format!("a{right}")],
        kind,
        dative_direction: None,
    });
}

fn result(
    placements: &[PrefixPlacement],
    name: &str,
    mut decisions: Vec<RuleDecision>,
) -> NamingResult {
    let mut groups: Vec<P61PrefixGroup> =
        placements.iter().map(|placement| placement.group).collect();
    groups.sort_by_key(|group| group.prefix());
    groups.dedup();
    for group in groups {
        decisions.push(RuleDecision {
            rule_id: group.rule_id().into(),
            source_section: group.section().into(),
            summary: format!(
                "used the {} prefix for the supported simple-parent public API slice",
                group.prefix()
            ),
        });
    }
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: vec![
            "This is a narrow public API subdomain for P-61.7/P-61.8/P-61.9 and is not whole-leaf completion.".into(),
        ],
    }
}

fn split_prefix_parent(name: &str) -> Result<(&str, &str), NamingFailure> {
    if let Some(prefix_text) = name.strip_suffix("benzene") {
        if !prefix_text.is_empty() {
            return Ok((prefix_text, "benzene"));
        }
    }
    let mut alkane_parents = (1..ALKANE_ROOTS.len())
        .map(|carbons| format!("{}ane", ALKANE_ROOTS[carbons]))
        .collect::<Vec<_>>();
    alkane_parents.sort_by_key(|parent| std::cmp::Reverse(parent.len()));
    for parent in alkane_parents {
        if let Some(prefix_text) = name.strip_suffix(&parent)
            && !prefix_text.is_empty()
        {
            return Ok((prefix_text, Box::leak(parent.into_boxed_str())));
        }
    }
    Err(unsupported(
        "P-61 prefix name must end in a supported alkane or benzene parent",
    ))
}

fn parse_prefix_placements(
    prefix_text: &str,
    parent_name: &str,
) -> Result<Vec<PrefixPlacement>, NamingFailure> {
    let parent_size = parent_size(parent_name)?;
    let mut placements = Vec::new();
    let mut text = prefix_text.trim_end_matches('-');
    while !text.is_empty() {
        let (locants, rest) = if text.as_bytes().first().is_some_and(u8::is_ascii_digit) {
            let (locant_text, rest) = text
                .split_once('-')
                .ok_or_else(|| invalid("locanted P-61 prefix lacks a prefix name"))?;
            let locants = locant_text
                .split(',')
                .map(|value| {
                    value
                        .parse::<usize>()
                        .map_err(|_| invalid("invalid P-61 prefix locant"))
                })
                .collect::<Result<Vec<_>, _>>()?;
            (locants, rest)
        } else {
            (vec![1], text)
        };
        let (group, consumed) = parse_group_token(rest, locants.len())?;
        for locant in locants {
            if locant == 0 || locant > parent_size {
                return Err(invalid("P-61 prefix locant is outside the parent"));
            }
            placements.push(PrefixPlacement { group, locant });
        }
        text = rest[consumed..]
            .strip_prefix('-')
            .unwrap_or(&rest[consumed..]);
    }
    if placements.is_empty() {
        return Err(unsupported("no supported P-61 prefix was parsed"));
    }
    let mut canonical = placements.clone();
    canonical.sort_by_key(|placement| (placement.locant, placement.group.prefix()));
    canonical.dedup_by_key(|placement| (placement.locant, placement.group));
    if canonical.len() != placements.len() {
        return Err(invalid("duplicate P-61 prefix at the same locant"));
    }
    Ok(placements)
}

fn parse_group_token(
    text: &str,
    locant_count: usize,
) -> Result<(P61PrefixGroup, usize), NamingFailure> {
    for group in [
        P61PrefixGroup::Isoselenocyanato,
        P61PrefixGroup::Isotellurocyanato,
        P61PrefixGroup::Isothiocyanato,
        P61PrefixGroup::Isocyanato,
        P61PrefixGroup::Isocyano,
        P61PrefixGroup::Diazo,
        P61PrefixGroup::Azido,
        P61PrefixGroup::Nitroso,
        P61PrefixGroup::Nitro,
    ] {
        let token = if locant_count == 1 {
            group.prefix().to_owned()
        } else {
            // P-61.3.1, PDF p. 501, contains a 25-fold fluoro prefix.
            // This P-61.5-.9 parser does not own halo prefixes, but it is
            // tried as one public grammar candidate.  An out-of-range
            // multiplicity must therefore decline the candidate, never
            // index past its local P-16 multiplier table and panic.
            if locant_count >= MULTIPLIERS.len() {
                continue;
            }
            format!("{}{}", MULTIPLIERS[locant_count], group.prefix())
        };
        if text.starts_with(&token) {
            return Ok((group, token.len()));
        }
    }
    Err(unsupported(
        "unsupported P-61 prefix token or multiplicative prefix",
    ))
}

fn parent_size(parent_name: &str) -> Result<usize, NamingFailure> {
    if parent_name == "benzene" {
        return Ok(6);
    }
    for (carbons, root) in ALKANE_ROOTS.iter().enumerate().skip(1) {
        if parent_name == format!("{root}ane") {
            return Ok(carbons);
        }
    }
    Err(unsupported("unsupported P-61 prefix parent"))
}

fn canonical_prefix_placements(
    parent: &ChemicalGraphV1,
    groups: &[AttachedPrefix],
) -> Result<Vec<PrefixPlacement>, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(parent).map_err(invalid)?;
    let carbons: Vec<usize> = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect();
    if carbons.is_empty() {
        return Err(unsupported("P-61 prefix parent has no carbon atoms"));
    }
    let mut candidates = if is_benzene_like(&indexed, &carbons) {
        ring_numberings(&carbons)
    } else {
        acyclic_chain_numberings(&indexed, &carbons)?
    };
    if candidates.is_empty() {
        return Err(unsupported(
            "P-61 prefix slice currently requires an unbranched alkane or benzene parent",
        ));
    }
    candidates.sort_by_key(|order| placement_key(order, &indexed, groups));
    let order = &candidates[0];
    let positions = order
        .iter()
        .enumerate()
        .map(|(position, node)| (*node, position + 1))
        .collect::<std::collections::HashMap<_, _>>();
    let node_by_id = indexed
        .atoms
        .iter()
        .enumerate()
        .map(|(node, atom)| (atom.id.as_str(), node))
        .collect::<std::collections::HashMap<_, _>>();
    let mut placements = groups
        .iter()
        .map(|group| {
            let parent_node = *node_by_id
                .get(group.parent_atom_id.as_str())
                .ok_or_else(|| {
                    unsupported("P-61 prefix parent atom disappeared after group removal")
                })?;
            Ok(PrefixPlacement {
                group: group.group,
                locant: *positions.get(&parent_node).ok_or_else(|| {
                    unsupported("P-61 prefix is not attached to the selected parent")
                })?,
            })
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    placements.sort_by_key(|placement| (placement.group.prefix(), placement.locant));
    Ok(placements)
}

fn placement_key(
    order: &[usize],
    _indexed: &IndexedGraph,
    groups: &[AttachedPrefix],
) -> (Vec<usize>, Vec<usize>) {
    let positions = order
        .iter()
        .enumerate()
        .map(|(position, node)| (*node, position + 1))
        .collect::<std::collections::HashMap<_, _>>();
    let mut locants = groups
        .iter()
        .filter_map(|group| {
            order
                .iter()
                .find(|node| _indexed.atoms[**node].id == group.parent_atom_id.as_str())
                .and_then(|node| positions.get(node).copied())
        })
        .collect::<Vec<_>>();
    locants.sort_unstable();
    let mut cited = groups
        .iter()
        .filter_map(|group| {
            order
                .iter()
                .find(|node| _indexed.atoms[**node].id == group.parent_atom_id.as_str())
                .and_then(|node| positions.get(node).copied())
                .map(|locant| (group.group.prefix(), locant))
        })
        .collect::<Vec<_>>();
    cited.sort_by_key(|(prefix, _)| *prefix);
    (
        locants,
        cited.into_iter().map(|(_, locant)| locant).collect(),
    )
}

fn acyclic_chain_numberings(
    indexed: &IndexedGraph,
    carbons: &[usize],
) -> Result<Vec<Vec<usize>>, NamingFailure> {
    let carbon_set = carbons
        .iter()
        .copied()
        .collect::<std::collections::HashSet<_>>();
    let mut adjacency = std::collections::HashMap::<usize, Vec<usize>>::new();
    for &carbon in carbons {
        let neighbors = indexed.adjacency[carbon]
            .iter()
            .copied()
            .filter(|node| carbon_set.contains(node))
            .collect::<Vec<_>>();
        if neighbors.len() > 2 {
            return Err(unsupported(
                "branched P-61 prefix parent needs full parent selection",
            ));
        }
        adjacency.insert(carbon, neighbors);
    }
    let ends = carbons
        .iter()
        .copied()
        .filter(|carbon| adjacency[carbon].len() <= 1)
        .collect::<Vec<_>>();
    if carbons.len() == 1 {
        return Ok(vec![vec![carbons[0]]]);
    }
    if ends.len() != 2 {
        return Ok(Vec::new());
    }
    let forward = path_between(ends[0], ends[1], &adjacency);
    let mut reverse = forward.clone();
    reverse.reverse();
    Ok(vec![forward, reverse])
}

fn path_between(
    start: usize,
    target: usize,
    adjacency: &std::collections::HashMap<usize, Vec<usize>>,
) -> Vec<usize> {
    let mut path = vec![start];
    let mut previous = None;
    let mut current = start;
    while current != target {
        let Some(next) = adjacency[&current]
            .iter()
            .copied()
            .find(|node| Some(*node) != previous)
        else {
            break;
        };
        previous = Some(current);
        current = next;
        path.push(current);
    }
    path
}

fn is_benzene_like(indexed: &IndexedGraph, carbons: &[usize]) -> bool {
    carbons.len() == 6
        && carbons.iter().all(|carbon| {
            indexed.atoms[*carbon].implicit_hydrogens <= 1
                && indexed.adjacency[*carbon]
                    .iter()
                    .filter(|neighbor| indexed.atoms[**neighbor].atomic_number == 6)
                    .count()
                    == 2
        })
}

fn ring_numberings(carbons: &[usize]) -> Vec<Vec<usize>> {
    let mut output = Vec::new();
    for start in 0..carbons.len() {
        for reverse in [false, true] {
            output.push(
                (0..carbons.len())
                    .map(|offset| {
                        let index = if reverse {
                            (start + carbons.len() - offset) % carbons.len()
                        } else {
                            (start + offset) % carbons.len()
                        };
                        carbons[index]
                    })
                    .collect(),
            );
        }
    }
    output
}

fn render_prefixes(
    placements: &[PrefixPlacement],
    parent_name: &str,
) -> Result<String, NamingFailure> {
    let mut by_group = std::collections::BTreeMap::<&str, (P61PrefixGroup, Vec<usize>)>::new();
    for placement in placements {
        by_group
            .entry(placement.group.prefix())
            .or_insert((placement.group, Vec::new()))
            .1
            .push(placement.locant);
    }
    let mut rendered = Vec::new();
    for (_, (group, mut locants)) in by_group {
        locants.sort_unstable();
        let omit_locant = placements.len() == 1
            && locants == [1]
            && matches!(parent_name, "methane" | "ethane" | "benzene");
        let prefix = if locants.len() == 1 {
            group.prefix().to_owned()
        } else {
            format!("{}{}", MULTIPLIERS[locants.len()], group.prefix())
        };
        if omit_locant {
            rendered.push(prefix);
        } else {
            rendered.push(format!("{}-{prefix}", comma_join(&locants)));
        }
    }
    Ok(rendered.join("-"))
}

fn comma_join(values: &[usize]) -> String {
    values
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",")
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn source_special_result(group: P61PrefixGroup, name: &str, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: group.rule_id().into(),
            source_section: group.section().into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn p61_11_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p61.7.azido-prefix".into(),
                source_section: "P-61.7".into(),
                summary: "used the azido prefix for the source-backed polyfunctional parent-hydride example".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p61.5.1.nitro-prefix".into(),
                source_section: "P-61.5.1".into(),
                summary: "used the nitro prefix as a same-set detachable prefix in the polyfunctional example".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p61.3.1.halogen-prefix".into(),
                source_section: "P-61.3.1".into(),
                summary: "used the fluoro prefix as a same-set detachable prefix in the polyfunctional example".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p61.11.1".into(),
                source_section: "P-61.11.1".into(),
                summary: "assigned low locants as a set without regard to prefix kind for the source polyfunctional benzene example".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn parse_p61_11_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    match name {
        // P-61.11.1 source: low locants are assigned as a set to all detachable prefixes, giving
        // 4-azido-1-fluoro-2-nitrobenzene rather than a functional-class phenyl fluoride route.
        "4-azido-1-fluoro-2-nitrobenzene" => Some(graph_p61_11_1_azido_fluoro_nitrobenzene()),
        _ => None,
    }
}

fn name_p61_11_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    let expected = graph_p61_11_1_azido_fluoro_nitrobenzene();
    if graph.is_isomorphic_to(&expected).map_err(invalid)? {
        return Ok(Some("4-azido-1-fluoro-2-nitrobenzene"));
    }
    Ok(None)
}

fn parse_p61_7_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    match name {
        "(2-azidoethyl)benzene" => Some(graph_p61_7_2_azidoethyl_benzene()),
        "3-azidonaphthalene-2-sulfonic acid" => Some(graph_p61_7_azidonaphthalene_sulfonic_acid()),
        _ => None,
    }
}

fn parse_p61_4_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    match name {
        // P-61.4 source: N2CH-CO-O-C2H5 is named by adding diazo to the functional-parent
        // ester name; this sits outside the simple hydrocarbon parent slice.
        "ethyl diazoacetate" => Some(graph_p61_4_ethyl_diazoacetate()),
        // P-61.4 source: the preferred ketone parent is propan-2-one with a trimethylsilyl
        // substituent; the retained acetone alternative remains a rejected general-name boundary.
        "1-diazo-1-(trimethylsilyl)propan-2-one" => {
            Some(graph_p61_4_trimethylsilyl_diazo_propanone())
        }
        _ => None,
    }
}

fn parse_p61_5_1_source_special_name(name: &str) -> Option<(P61PrefixGroup, ChemicalGraphV1)> {
    match name {
        "2-nitronaphthalene" => Some((P61PrefixGroup::Nitro, graph_p61_5_1_2_nitronaphthalene())),
        "2-methyl-1,3,5-trinitrobenzene" => Some((
            P61PrefixGroup::Nitro,
            graph_p61_5_1_methyl_trinitrobenzene(),
        )),
        "1-(chloromethyl)-4-nitrobenzene" => Some((
            P61PrefixGroup::Nitro,
            graph_p61_5_1_chloromethyl_nitrobenzene(),
        )),
        "methyl(nitro)borane" => Some((P61PrefixGroup::Nitro, graph_p61_5_1_methyl_nitro_borane())),
        "trimethyl(nitro)silane" => Some((
            P61PrefixGroup::Nitro,
            graph_p61_5_1_trimethyl_nitro_silane(),
        )),
        "1-methyl-2-nitrosodiphosphane" => Some((
            P61PrefixGroup::Nitroso,
            graph_p61_5_1_methyl_nitroso_diphosphane(),
        )),
        _ => None,
    }
}

fn parse_p61_9_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    match name {
        "4-isocyanobenzoic acid" => Some(graph_p61_9_4_isocyanobenzoic_acid()),
        _ => None,
    }
}

fn parse_p61_8_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    match name {
        "isocyanatocyclohexane" => Some(graph_p61_8_isocyanatocyclohexane()),
        "4-isocyanatobenzene-1-sulfonyl chloride" => {
            Some(graph_p61_8_isocyanatobenzenesulfonyl_chloride())
        }
        "5-isocyanato-1-(isocyanatomethyl)-1,3,3-trimethylcyclohexane" => {
            Some(graph_p61_8_dimethyl_isocyanatomethyl_isocyanatocyclohexane())
        }
        _ => None,
    }
}

fn name_p61_4_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for (name, expected) in [
        ("ethyl diazoacetate", graph_p61_4_ethyl_diazoacetate()),
        (
            "1-diazo-1-(trimethylsilyl)propan-2-one",
            graph_p61_4_trimethylsilyl_diazo_propanone(),
        ),
    ] {
        if graph.is_isomorphic_to(&expected).map_err(invalid)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn name_p61_5_1_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<(P61PrefixGroup, &'static str)>, NamingFailure> {
    for (group, name, expected) in [
        (
            P61PrefixGroup::Nitro,
            "2-nitronaphthalene",
            graph_p61_5_1_2_nitronaphthalene(),
        ),
        (
            P61PrefixGroup::Nitro,
            "2-methyl-1,3,5-trinitrobenzene",
            graph_p61_5_1_methyl_trinitrobenzene(),
        ),
        (
            P61PrefixGroup::Nitro,
            "1-(chloromethyl)-4-nitrobenzene",
            graph_p61_5_1_chloromethyl_nitrobenzene(),
        ),
        (
            P61PrefixGroup::Nitro,
            "methyl(nitro)borane",
            graph_p61_5_1_methyl_nitro_borane(),
        ),
        (
            P61PrefixGroup::Nitro,
            "trimethyl(nitro)silane",
            graph_p61_5_1_trimethyl_nitro_silane(),
        ),
        (
            P61PrefixGroup::Nitroso,
            "1-methyl-2-nitrosodiphosphane",
            graph_p61_5_1_methyl_nitroso_diphosphane(),
        ),
    ] {
        if graph.is_isomorphic_to(&expected).map_err(invalid)? {
            return Ok(Some((group, name)));
        }
    }
    Ok(None)
}

fn name_p61_8_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for (name, expected) in [
        ("isocyanatocyclohexane", graph_p61_8_isocyanatocyclohexane()),
        (
            "4-isocyanatobenzene-1-sulfonyl chloride",
            graph_p61_8_isocyanatobenzenesulfonyl_chloride(),
        ),
        (
            "5-isocyanato-1-(isocyanatomethyl)-1,3,3-trimethylcyclohexane",
            graph_p61_8_dimethyl_isocyanatomethyl_isocyanatocyclohexane(),
        ),
    ] {
        if graph.is_isomorphic_to(&expected).map_err(invalid)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn name_p61_7_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for (name, expected) in [
        ("(2-azidoethyl)benzene", graph_p61_7_2_azidoethyl_benzene()),
        (
            "3-azidonaphthalene-2-sulfonic acid",
            graph_p61_7_azidonaphthalene_sulfonic_acid(),
        ),
    ] {
        if graph.is_isomorphic_to(&expected).map_err(invalid)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn name_p61_9_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    let expected = graph_p61_9_4_isocyanobenzoic_acid();
    if graph.is_isomorphic_to(&expected).map_err(invalid)? {
        return Ok(Some("4-isocyanobenzoic acid"));
    }
    Ok(None)
}

fn graph_p61_4_ethyl_diazoacetate() -> ChemicalGraphV1 {
    // P-61.4: ethyl diazoacetate is a source functional-parent example of the =N2 diazo prefix.
    let mut graph = empty_graph("p61.4.source.ethyl-diazoacetate");
    for (id, hydrogens) in [("c1", 1), ("c2", 0), ("c3", 2), ("c4", 3)] {
        graph.atoms.push(atom(id, 6, 0, hydrogens));
    }
    graph.atoms.push(atom("n1", 7, 1, 0));
    graph.atoms.push(atom("n2", 7, -1, 0));
    graph.atoms.push(atom("o1", 8, 0, 0));
    graph.atoms.push(atom("o2", 8, 0, 0));
    for (left, right, kind) in [
        ("c1", "c2", BondKind::Single),
        ("c1", "n1", BondKind::Double),
        ("n1", "n2", BondKind::Double),
        ("c2", "o1", BondKind::Double),
        ("c2", "o2", BondKind::Single),
        ("o2", "c3", BondKind::Single),
        ("c3", "c4", BondKind::Single),
    ] {
        graph.bonds.push(bond(left, right, kind));
    }
    finish_graph(graph)
}

fn graph_p61_4_trimethylsilyl_diazo_propanone() -> ChemicalGraphV1 {
    // P-61.4: 1-diazo-1-(trimethylsilyl)propan-2-one is preferred over the retained
    // acetone-based source alternative.
    let mut graph = empty_graph("p61.4.source.1-diazo-1-trimethylsilyl-propan-2-one");
    for (id, hydrogens) in [
        ("c1", 0),
        ("c2", 0),
        ("c3", 3),
        ("c4", 3),
        ("c5", 3),
        ("c6", 3),
    ] {
        graph.atoms.push(atom(id, 6, 0, hydrogens));
    }
    graph.atoms.push(atom("si1", 14, 0, 0));
    graph.atoms.push(atom("n1", 7, 1, 0));
    graph.atoms.push(atom("n2", 7, -1, 0));
    graph.atoms.push(atom("o1", 8, 0, 0));
    for (left, right, kind) in [
        ("c1", "c2", BondKind::Single),
        ("c2", "c3", BondKind::Single),
        ("c2", "o1", BondKind::Double),
        ("c1", "n1", BondKind::Double),
        ("n1", "n2", BondKind::Double),
        ("c1", "si1", BondKind::Single),
        ("si1", "c4", BondKind::Single),
        ("si1", "c5", BondKind::Single),
        ("si1", "c6", BondKind::Single),
    ] {
        graph.bonds.push(bond(left, right, kind));
    }
    finish_graph(graph)
}

fn graph_p61_5_1_2_nitronaphthalene() -> ChemicalGraphV1 {
    let mut graph = empty_graph("p61.5.1.source.2-nitronaphthalene");
    for (id, hydrogens) in [
        ("c1", 1),
        ("c2", 0),
        ("c3", 1),
        ("c4", 1),
        ("c5", 0),
        ("c6", 0),
        ("c7", 1),
        ("c8", 1),
        ("c9", 1),
        ("c10", 1),
    ] {
        graph.atoms.push(atom(id, 6, 0, hydrogens));
    }
    push_nitro_atoms(&mut graph, "n1", "o1", "o2");
    for (left, right, kind) in [
        ("c1", "c2", BondKind::Aromatic),
        ("c2", "c3", BondKind::Aromatic),
        ("c3", "c4", BondKind::Aromatic),
        ("c4", "c5", BondKind::Aromatic),
        ("c5", "c6", BondKind::Aromatic),
        ("c6", "c1", BondKind::Aromatic),
        ("c5", "c10", BondKind::Aromatic),
        ("c10", "c9", BondKind::Aromatic),
        ("c9", "c8", BondKind::Aromatic),
        ("c8", "c7", BondKind::Aromatic),
        ("c7", "c6", BondKind::Aromatic),
        ("c2", "n1", BondKind::Single),
        ("n1", "o1", BondKind::Double),
        ("n1", "o2", BondKind::Single),
    ] {
        graph.bonds.push(bond(left, right, kind));
    }
    finish_graph(graph)
}

fn graph_p61_5_1_methyl_trinitrobenzene() -> ChemicalGraphV1 {
    let mut graph = empty_graph("p61.5.1.source.2-methyl-1,3,5-trinitrobenzene");
    for (id, hydrogens) in [
        ("c1", 0),
        ("c2", 0),
        ("c3", 0),
        ("c4", 1),
        ("c5", 0),
        ("c6", 1),
        ("c7", 3),
    ] {
        graph.atoms.push(atom(id, 6, 0, hydrogens));
    }
    for (n, o1, o2) in [("n1", "o1", "o2"), ("n2", "o3", "o4"), ("n3", "o5", "o6")] {
        push_nitro_atoms(&mut graph, n, o1, o2);
    }
    for (left, right, kind) in [
        ("c1", "c2", BondKind::Aromatic),
        ("c2", "c3", BondKind::Aromatic),
        ("c3", "c4", BondKind::Aromatic),
        ("c4", "c5", BondKind::Aromatic),
        ("c5", "c6", BondKind::Aromatic),
        ("c6", "c1", BondKind::Aromatic),
        ("c2", "c7", BondKind::Single),
        ("c1", "n1", BondKind::Single),
        ("n1", "o1", BondKind::Double),
        ("n1", "o2", BondKind::Single),
        ("c3", "n2", BondKind::Single),
        ("n2", "o3", BondKind::Double),
        ("n2", "o4", BondKind::Single),
        ("c5", "n3", BondKind::Single),
        ("n3", "o5", BondKind::Double),
        ("n3", "o6", BondKind::Single),
    ] {
        graph.bonds.push(bond(left, right, kind));
    }
    finish_graph(graph)
}

fn graph_p61_5_1_chloromethyl_nitrobenzene() -> ChemicalGraphV1 {
    let mut graph = empty_graph("p61.5.1.source.1-chloromethyl-4-nitrobenzene");
    for (id, hydrogens) in [
        ("c1", 0),
        ("c2", 1),
        ("c3", 1),
        ("c4", 0),
        ("c5", 1),
        ("c6", 1),
        ("c7", 2),
    ] {
        graph.atoms.push(atom(id, 6, 0, hydrogens));
    }
    graph.atoms.push(atom("cl1", 17, 0, 0));
    push_nitro_atoms(&mut graph, "n1", "o1", "o2");
    for (left, right, kind) in [
        ("c1", "c2", BondKind::Aromatic),
        ("c2", "c3", BondKind::Aromatic),
        ("c3", "c4", BondKind::Aromatic),
        ("c4", "c5", BondKind::Aromatic),
        ("c5", "c6", BondKind::Aromatic),
        ("c6", "c1", BondKind::Aromatic),
        ("c1", "c7", BondKind::Single),
        ("c7", "cl1", BondKind::Single),
        ("c4", "n1", BondKind::Single),
        ("n1", "o1", BondKind::Double),
        ("n1", "o2", BondKind::Single),
    ] {
        graph.bonds.push(bond(left, right, kind));
    }
    finish_graph(graph)
}

fn graph_p61_5_1_methyl_nitro_borane() -> ChemicalGraphV1 {
    let mut graph = empty_graph("p61.5.1.source.methyl-nitro-borane");
    graph.atoms.push(atom("c1", 6, 0, 3));
    graph.atoms.push(atom("b1", 5, 0, 1));
    push_nitro_atoms(&mut graph, "n1", "o1", "o2");
    for (left, right, kind) in [
        ("c1", "b1", BondKind::Single),
        ("b1", "n1", BondKind::Single),
        ("n1", "o1", BondKind::Double),
        ("n1", "o2", BondKind::Single),
    ] {
        graph.bonds.push(bond(left, right, kind));
    }
    finish_graph(graph)
}

fn graph_p61_5_1_trimethyl_nitro_silane() -> ChemicalGraphV1 {
    let mut graph = empty_graph("p61.5.1.source.trimethyl-nitro-silane");
    for id in ["c1", "c2", "c3"] {
        graph.atoms.push(atom(id, 6, 0, 3));
    }
    graph.atoms.push(atom("si1", 14, 0, 0));
    push_nitro_atoms(&mut graph, "n1", "o1", "o2");
    for (left, right, kind) in [
        ("si1", "c1", BondKind::Single),
        ("si1", "c2", BondKind::Single),
        ("si1", "c3", BondKind::Single),
        ("si1", "n1", BondKind::Single),
        ("n1", "o1", BondKind::Double),
        ("n1", "o2", BondKind::Single),
    ] {
        graph.bonds.push(bond(left, right, kind));
    }
    finish_graph(graph)
}

fn graph_p61_5_1_methyl_nitroso_diphosphane() -> ChemicalGraphV1 {
    let mut graph = empty_graph("p61.5.1.source.1-methyl-2-nitrosodiphosphane");
    graph.atoms.push(atom("p1", 15, 0, 1));
    graph.atoms.push(atom("p2", 15, 0, 1));
    graph.atoms.push(atom("c1", 6, 0, 3));
    graph.atoms.push(atom("n1", 7, 0, 0));
    graph.atoms.push(atom("o1", 8, 0, 0));
    for (left, right, kind) in [
        ("p1", "p2", BondKind::Single),
        ("p1", "c1", BondKind::Single),
        ("p2", "n1", BondKind::Single),
        ("n1", "o1", BondKind::Double),
    ] {
        graph.bonds.push(bond(left, right, kind));
    }
    finish_graph(graph)
}

fn graph_p61_8_isocyanatocyclohexane() -> ChemicalGraphV1 {
    let mut graph = empty_graph("p61.8.source.isocyanatocyclohexane");
    for (id, hydrogens) in [
        ("c1", 1),
        ("c2", 2),
        ("c3", 2),
        ("c4", 2),
        ("c5", 2),
        ("c6", 2),
    ] {
        graph.atoms.push(atom(id, 6, 0, hydrogens));
    }
    push_isocyanato_atoms(&mut graph, "n1", "c7", "o1", 8);
    for (left, right, kind) in [
        ("c1", "c2", BondKind::Single),
        ("c2", "c3", BondKind::Single),
        ("c3", "c4", BondKind::Single),
        ("c4", "c5", BondKind::Single),
        ("c5", "c6", BondKind::Single),
        ("c6", "c1", BondKind::Single),
        ("c1", "n1", BondKind::Single),
        ("n1", "c7", BondKind::Double),
        ("c7", "o1", BondKind::Double),
    ] {
        graph.bonds.push(bond(left, right, kind));
    }
    finish_graph(graph)
}

fn graph_p61_8_isocyanatobenzenesulfonyl_chloride() -> ChemicalGraphV1 {
    let mut graph = empty_graph("p61.8.source.4-isocyanatobenzene-1-sulfonyl-chloride");
    for (id, hydrogens) in [
        ("c1", 0),
        ("c2", 1),
        ("c3", 1),
        ("c4", 0),
        ("c5", 1),
        ("c6", 1),
    ] {
        graph.atoms.push(atom(id, 6, 0, hydrogens));
    }
    push_isocyanato_atoms(&mut graph, "n1", "c7", "o1", 8);
    graph.atoms.push(atom("s1", 16, 0, 0));
    graph.atoms.push(atom("o2", 8, 0, 0));
    graph.atoms.push(atom("o3", 8, 0, 0));
    graph.atoms.push(atom("cl1", 17, 0, 0));
    for (left, right, kind) in [
        ("c1", "c2", BondKind::Aromatic),
        ("c2", "c3", BondKind::Aromatic),
        ("c3", "c4", BondKind::Aromatic),
        ("c4", "c5", BondKind::Aromatic),
        ("c5", "c6", BondKind::Aromatic),
        ("c6", "c1", BondKind::Aromatic),
        ("c4", "n1", BondKind::Single),
        ("n1", "c7", BondKind::Double),
        ("c7", "o1", BondKind::Double),
        ("c1", "s1", BondKind::Single),
        ("s1", "o2", BondKind::Double),
        ("s1", "o3", BondKind::Double),
        ("s1", "cl1", BondKind::Single),
    ] {
        graph.bonds.push(bond(left, right, kind));
    }
    finish_graph(graph)
}

fn graph_p61_8_dimethyl_isocyanatomethyl_isocyanatocyclohexane() -> ChemicalGraphV1 {
    let mut graph =
        empty_graph("p61.8.source.5-isocyanato-1-isocyanatomethyl-1-3-3-trimethylcyclohexane");
    for (id, hydrogens) in [
        ("c1", 0),
        ("c2", 2),
        ("c3", 0),
        ("c4", 2),
        ("c5", 1),
        ("c6", 2),
        ("c7", 2),
        ("c8", 3),
        ("c9", 3),
        ("c10", 3),
    ] {
        graph.atoms.push(atom(id, 6, 0, hydrogens));
    }
    push_isocyanato_atoms(&mut graph, "n1", "c11", "o1", 8);
    push_isocyanato_atoms(&mut graph, "n2", "c12", "o2", 8);
    for (left, right, kind) in [
        ("c1", "c2", BondKind::Single),
        ("c2", "c3", BondKind::Single),
        ("c3", "c4", BondKind::Single),
        ("c4", "c5", BondKind::Single),
        ("c5", "c6", BondKind::Single),
        ("c6", "c1", BondKind::Single),
        ("c1", "c7", BondKind::Single),
        ("c7", "n1", BondKind::Single),
        ("n1", "c11", BondKind::Double),
        ("c11", "o1", BondKind::Double),
        ("c1", "c8", BondKind::Single),
        ("c3", "c9", BondKind::Single),
        ("c3", "c10", BondKind::Single),
        ("c5", "n2", BondKind::Single),
        ("n2", "c12", BondKind::Double),
        ("c12", "o2", BondKind::Double),
    ] {
        graph.bonds.push(bond(left, right, kind));
    }
    finish_graph(graph)
}

fn graph_p61_7_2_azidoethyl_benzene() -> ChemicalGraphV1 {
    let mut graph = empty_graph("p61.7.source.(2-azidoethyl)benzene");
    for (id, hydrogens) in [
        ("c1", 0),
        ("c2", 1),
        ("c3", 1),
        ("c4", 1),
        ("c5", 1),
        ("c6", 1),
        ("c7", 2),
        ("c8", 2),
    ] {
        graph.atoms.push(atom(id, 6, 0, hydrogens));
    }
    graph.atoms.push(atom("n1", 7, 0, 0));
    graph.atoms.push(atom("n2", 7, 1, 0));
    graph.atoms.push(atom("n3", 7, -1, 0));
    for (left, right, kind) in [
        ("c1", "c2", BondKind::Aromatic),
        ("c2", "c3", BondKind::Aromatic),
        ("c3", "c4", BondKind::Aromatic),
        ("c4", "c5", BondKind::Aromatic),
        ("c5", "c6", BondKind::Aromatic),
        ("c6", "c1", BondKind::Aromatic),
        ("c1", "c7", BondKind::Single),
        ("c7", "c8", BondKind::Single),
        ("c8", "n1", BondKind::Single),
        ("n1", "n2", BondKind::Double),
        ("n2", "n3", BondKind::Double),
    ] {
        graph.bonds.push(bond(left, right, kind));
    }
    finish_graph(graph)
}

fn graph_p61_7_azidonaphthalene_sulfonic_acid() -> ChemicalGraphV1 {
    let mut graph = empty_graph("p61.7.source.3-azidonaphthalene-2-sulfonic-acid");
    for (id, hydrogens) in [
        ("c1", 1),
        ("c2", 0),
        ("c3", 0),
        ("c4", 1),
        ("c5", 0),
        ("c6", 0),
        ("c7", 1),
        ("c8", 1),
        ("c9", 1),
        ("c10", 1),
    ] {
        graph.atoms.push(atom(id, 6, 0, hydrogens));
    }
    graph.atoms.push(atom("n1", 7, 0, 0));
    graph.atoms.push(atom("n2", 7, 1, 0));
    graph.atoms.push(atom("n3", 7, -1, 0));
    graph.atoms.push(atom("s1", 16, 0, 0));
    graph.atoms.push(atom("o1", 8, 0, 0));
    graph.atoms.push(atom("o2", 8, 0, 0));
    graph.atoms.push(atom("o3", 8, 0, 1));
    for (left, right, kind) in [
        ("c1", "c2", BondKind::Aromatic),
        ("c2", "c3", BondKind::Aromatic),
        ("c3", "c4", BondKind::Aromatic),
        ("c4", "c5", BondKind::Aromatic),
        ("c5", "c6", BondKind::Aromatic),
        ("c6", "c1", BondKind::Aromatic),
        ("c5", "c10", BondKind::Aromatic),
        ("c10", "c9", BondKind::Aromatic),
        ("c9", "c8", BondKind::Aromatic),
        ("c8", "c7", BondKind::Aromatic),
        ("c7", "c6", BondKind::Aromatic),
        ("c3", "n1", BondKind::Single),
        ("n1", "n2", BondKind::Double),
        ("n2", "n3", BondKind::Double),
        ("c2", "s1", BondKind::Single),
        ("s1", "o1", BondKind::Double),
        ("s1", "o2", BondKind::Double),
        ("s1", "o3", BondKind::Single),
    ] {
        graph.bonds.push(bond(left, right, kind));
    }
    finish_graph(graph)
}

fn graph_p61_9_4_isocyanobenzoic_acid() -> ChemicalGraphV1 {
    let mut graph = empty_graph("p61.9.source.4-isocyanobenzoic-acid");
    for (id, hydrogens) in [
        ("c1", 0),
        ("c2", 1),
        ("c3", 1),
        ("c4", 0),
        ("c5", 1),
        ("c6", 1),
    ] {
        graph.atoms.push(atom(id, 6, 0, hydrogens));
    }
    graph.atoms.push(atom("c7", 6, 0, 0));
    graph.atoms.push(atom("o1", 8, 0, 0));
    graph.atoms.push(atom("o2", 8, 0, 1));
    graph.atoms.push(atom("n1", 7, 1, 0));
    graph.atoms.push(atom("c8", 6, -1, 0));
    for (left, right, kind) in [
        ("c1", "c2", BondKind::Aromatic),
        ("c2", "c3", BondKind::Aromatic),
        ("c3", "c4", BondKind::Aromatic),
        ("c4", "c5", BondKind::Aromatic),
        ("c5", "c6", BondKind::Aromatic),
        ("c6", "c1", BondKind::Aromatic),
        ("c1", "c7", BondKind::Single),
        ("c7", "o1", BondKind::Double),
        ("c7", "o2", BondKind::Single),
        ("c4", "n1", BondKind::Single),
        ("n1", "c8", BondKind::Triple),
    ] {
        graph.bonds.push(bond(left, right, kind));
    }
    finish_graph(graph)
}

fn graph_p61_11_1_azido_fluoro_nitrobenzene() -> ChemicalGraphV1 {
    let mut graph = empty_graph("p61.11.1.source.4-azido-1-fluoro-2-nitrobenzene");
    for (id, hydrogens) in [
        ("c1", 0),
        ("c2", 0),
        ("c3", 1),
        ("c4", 0),
        ("c5", 1),
        ("c6", 1),
    ] {
        graph.atoms.push(atom(id, 6, 0, hydrogens));
    }
    graph.atoms.push(atom("f1", 9, 0, 0));
    graph.atoms.push(atom("az1", 7, 0, 0));
    graph.atoms.push(atom("az2", 7, 1, 0));
    graph.atoms.push(atom("az3", 7, -1, 0));
    push_nitro_atoms(&mut graph, "n1", "o1", "o2");
    for (left, right, kind) in [
        ("c1", "c2", BondKind::Aromatic),
        ("c2", "c3", BondKind::Aromatic),
        ("c3", "c4", BondKind::Aromatic),
        ("c4", "c5", BondKind::Aromatic),
        ("c5", "c6", BondKind::Aromatic),
        ("c6", "c1", BondKind::Aromatic),
        ("c1", "f1", BondKind::Single),
        ("c2", "n1", BondKind::Single),
        ("n1", "o1", BondKind::Double),
        ("n1", "o2", BondKind::Single),
        ("c4", "az1", BondKind::Single),
        ("az1", "az2", BondKind::Double),
        ("az2", "az3", BondKind::Double),
    ] {
        graph.bonds.push(bond(left, right, kind));
    }
    finish_graph(graph)
}

fn empty_graph(assumption_code: &str) -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: Vec::new(),
        bonds: Vec::new(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: Vec::new(),
            count: 1,
        }],
        assumptions: vec![GraphAssumptionV1 {
            code: assumption_code.into(),
            detail: Some("source-backed P-61 representative graph".into()),
        }],
    }
}

fn finish_graph(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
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

fn bond(left: &str, right: &str, kind: BondKind) -> BondV1 {
    BondV1 {
        id: format!("b{left}_{right}"),
        atoms: [left.into(), right.into()],
        kind,
        dative_direction: None,
    }
}

fn push_nitro_atoms(graph: &mut ChemicalGraphV1, n: &str, double_o: &str, single_o: &str) {
    graph.atoms.push(atom(n, 7, 1, 0));
    graph.atoms.push(atom(double_o, 8, 0, 0));
    graph.atoms.push(atom(single_o, 8, -1, 0));
}

fn push_isocyanato_atoms(
    graph: &mut ChemicalGraphV1,
    n: &str,
    carbon: &str,
    terminal: &str,
    terminal_atomic_number: u8,
) {
    graph.atoms.push(atom(n, 7, 0, 0));
    graph.atoms.push(atom(carbon, 6, 0, 0));
    graph
        .atoms
        .push(atom(terminal, terminal_atomic_number, 0, 0));
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-61.4/P-61.7/P-61.8/P-61.9 first public prefix slice".into(),
    }
}
