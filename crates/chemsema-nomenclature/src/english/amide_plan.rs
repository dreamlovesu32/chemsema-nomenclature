//! P-66.1.1.3/P-66.1.7: actual amide N children and a distinct primary precursor.
use super::plan::{GroupRole, MappedNamePlan, SubstituentAttachment};
use crate::graph::{BondKind, ChemicalGraphV1, RadicalState};
use crate::{NamingFailure, NamingResult};

#[derive(Debug, Clone)]
pub struct MappedAmidePlan {
    graph: ChemicalGraphV1,
    parent: MappedNamePlan,
    nitrogen: String,
    children: Vec<SubstituentAttachment>,
}
impl MappedAmidePlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub fn parent(&self) -> &MappedNamePlan {
        &self.parent
    }
    pub fn nitrogen_children(&self) -> &[SubstituentAttachment] {
        &self.children
    }
    pub fn render(&self) -> Result<NamingResult, NamingFailure> {
        self.parent
            .render_amide_with_substituents(&self.nitrogen, &self.children)
    }
}

// P-66.1.1.3.1.1/P-41: carbonyl-bound N determines this suffix operation;
// the primary reference selects the corresponding acid parent with unchanged
// lower functions. Other principal classes or multiple amide sites do not enter.
pub fn plan_substituted_amide(
    g: &ChemicalGraphV1,
) -> Result<Option<MappedAmidePlan>, NamingFailure> {
    g.validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    // Implementation bound shared with the migrated parent/residue families;
    // decline before local perception on a large unrelated carbon graph.
    if g.atoms.len() > 256 || !g.atoms.iter().any(|a| a.atomic_number == 7) {
        return Ok(None);
    }
    if g.components.len() != 1
        || g.components[0].count != 1
        || !g.stereo.is_empty()
        || g.atoms
            .iter()
            .any(|a| a.isotope.is_some() || a.formal_charge != 0 || a.radical != RadicalState::None)
    {
        return Ok(None);
    }
    crate::engine::validate_public_graph_semantics(g)?;
    let facts = crate::chemistry::functional_occurrences(g)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let carbonyls = facts
        .iter()
        .filter_map(|f| {
            if let crate::chemistry::FunctionalOccurrence::Carbonyl { carbon, .. } = f {
                Some(carbon)
            } else {
                None
            }
        })
        .collect::<Vec<_>>();
    let mut sites = Vec::new();
    for carbon in carbonyls {
        for b in g
            .bonds
            .iter()
            .filter(|b| b.kind == BondKind::Single && b.atoms.contains(carbon))
        {
            let other = b.atoms.iter().find(|id| *id != carbon).unwrap();
            if let Some(n) = g
                .atoms
                .iter()
                .find(|a| &a.id == other && a.atomic_number == 7)
            {
                sites.push((carbon, n));
            }
        }
    }
    let [(carbon, n)] = sites.as_slice() else {
        return Ok(None);
    };
    if n.implicit_hydrogens == 2 {
        return Ok(None);
    }
    let links = g
        .bonds
        .iter()
        .filter(|b| b.atoms.contains(&n.id))
        .collect::<Vec<_>>();
    if links.len() + usize::from(n.implicit_hydrogens) != 3
        || links.iter().any(|b| {
            b.kind != BondKind::Single
                || !b
                    .atoms
                    .iter()
                    .filter(|id| *id != &n.id)
                    .all(|id| g.atoms.iter().any(|a| &a.id == id && a.atomic_number == 6))
        })
    {
        return Ok(None);
    }
    let Some((children, accounted)) =
        super::amine_plan::subordinate_amino_children(g, &n.id, carbon)?
    else {
        return Ok(None);
    };
    if children.is_empty() || children.len() > 2 {
        return Ok(None);
    }
    let mut reference = g.clone();
    reference
        .atoms
        .retain(|a| a.id == n.id || !accounted.contains(&a.id));
    reference.bonds.retain(|b| {
        b.atoms
            .iter()
            .all(|id| reference.atoms.iter().any(|a| &a.id == id))
    });
    reference.components[0]
        .atoms
        .retain(|id| reference.atoms.iter().any(|a| &a.id == id));
    reference
        .atoms
        .iter_mut()
        .find(|a| a.id == n.id)
        .unwrap()
        .implicit_hydrogens = 2;
    let Some(parent) = super::plan::plan_organic_graph(&reference)?.and_then(|p| p.structure)
    else {
        return Ok(None);
    };
    if parent
        .groups()
        .iter()
        .filter(|g| g.role == GroupRole::PrincipalAmide)
        .count()
        != 1
    {
        return Ok(None);
    }
    let plan = MappedAmidePlan {
        graph: g.clone(),
        parent,
        nitrogen: n.id.clone(),
        children,
    };
    plan.render()?;
    Ok(Some(plan))
}
