//! P-65.6.3.3.7.1. One O-organyl port on an imidic or hydrazonic site.
use super::{
    ester_assembly::{attach_fragments, fragment},
    *,
};
use crate::english::{
    functional_acyl::{FunctionalAcylKind as K, MappedFunctionalAcyl, plan_functional_acyl},
    imidic_site::{self, Operation},
    organic_parser, plan,
};
const RULE: &str = "P-65.6.3.3.7.1";
#[derive(Debug, Clone)]
pub struct ImidatePlan {
    original: ChemicalGraphV1,
    acyl: MappedFunctionalAcyl,
    arm: SubstituentAttachment,
}
impl ImidatePlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.original
    }
    pub(super) fn mapping_decision(&self) -> RuleDecision {
        trace(
            RULE,
            &format!(
                "mapped C=N site {:?}, ester O {} and organyl root {}",
                self.acyl.sites,
                self.arm.attachment_atom,
                child(&self.arm).attachment_atom
            ),
        )
    }
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        if kind == NameKind::Retained {
            return Err(failure("complete imidic ester is not a retained parent"));
        }
        if let Some(issue) = self
            .acyl
            .preferred_issue()
            .or_else(|| plan::substituent_preferred_issue(child(&self.arm)))
        {
            return Err(issue);
        }
        let organyl = plan::residue_branch_word(child(&self.arm))?;
        let suffix = imidic_site::word(&self.acyl, Operation::Ester)?;
        let mut out = result(format!("{organyl} {suffix}"), NameKind::Preferred, RULE);
        out.decisions.push(self.mapping_decision());
        Ok(out)
    }
}
pub fn plan_imidate(g: &ChemicalGraphV1) -> Result<Option<ImidatePlan>, NamingFailure> {
    if !g.atoms.iter().any(|a| a.atomic_number == 7)
        || g.atoms.iter().filter(|a| a.atomic_number == 8).count() != 1
        || g.atoms
            .iter()
            .any(|a| !matches!(a.atomic_number, 6 | 7 | 8 | 9 | 17 | 35 | 53))
        || !closed(g)
    {
        return Ok(None);
    }
    let o = g.atoms.iter().find(|a| a.atomic_number == 8).unwrap();
    if o.implicit_hydrogens != 0 {
        return Ok(None);
    }
    let ends = adjacent(g, &o.id);
    if ends.len() != 2
        || ends
            .iter()
            .any(|(c, k)| c.atomic_number != 6 || *k != BondKind::Single)
    {
        return Ok(None);
    }
    let mut sites = Vec::new();
    for (c, _) in ends {
        for (n, b) in adjacent(g, &c.id) {
            if b == BondKind::Double
                && let Some((K::Imino | K::Hydrazinylidene, ligand)) = imidic_site::terminal(g, n)
            {
                sites.push((c, n, ligand));
            }
        }
    }
    let [(c, n, ligand)] = sites.as_slice() else {
        return Ok(None);
    };
    if g.atoms
        .iter()
        .any(|a| a.atomic_number == 7 && a.id != n.id && Some(a.id.as_str()) != *ligand)
    {
        return Ok(None);
    }
    let allowed = g
        .atoms
        .iter()
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    let acid = crate::english::rooted_residue::component(g, &c.id, &o.id, &allowed);
    let rest = allowed.difference(&acid).cloned().collect::<BTreeSet<_>>();
    if rest.len() < 2 {
        return Ok(None);
    } // ring closure
    let Some(arm) = plan::chalcogen_residue::attachment(g, &c.id, &o.id, &rest, 0)? else {
        return Ok(None);
    };
    let SubstituentStructure::ChalcogenEther { atoms, .. } = &arm.structure else {
        return Ok(None);
    };
    if atoms.len() + 1 != rest.len() || atoms.iter().any(|id| !rest.contains(id)) {
        return Ok(None);
    }
    let (mut f, _) = fragment(g, &acid, &c.id);
    f.set_free_valence_topology(FreeValenceTopologyV1 {
        sites: vec![FreeValenceSiteV1 {
            atom: c.id.clone(),
            order: FreeValenceOrderV1::Single,
        }],
    })
    .map_err(|m| invalid(&m))?;
    let Some(acyl) = plan_functional_acyl(&f)? else {
        return Ok(None);
    };
    Ok(Some(ImidatePlan {
        original: g.clone(),
        acyl,
        arm,
    }))
}
pub(super) fn analyze_source(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    let Some((word, suffix)) = name.split_once(' ') else {
        return Ok(None);
    };
    if !(suffix.ends_with("imidate") || suffix.ends_with("hydrazonate"))
        || word.is_empty()
        || suffix.contains(' ')
    {
        return Ok(None);
    }
    let Some((parsed, K::Imino | K::Hydrazinylidene)) = imidic_site::parse(suffix, Operation::Ester)? else {
        return Ok(None);
    };
    let [(c, _)] = parsed.sites.as_slice() else {
        return Ok(None);
    };
    let Some(unit) = organic_parser::parse_carbon_residue_word(word)? else {
        return Ok(None);
    };
    let arm = organic_parser::carbon_child_ast_graph(&unit.unit)?;
    if arm
        .0
        .atoms
        .iter()
        .any(|a| !matches!(a.atomic_number, 6 | 9 | 17 | 35 | 53))
    {
        return Ok(None);
    }
    let mut acid = parsed.fragment;
    acid.set_free_valence_topology(FreeValenceTopologyV1 { sites: Vec::new() })
        .map_err(|m| invalid(&m))?;
    crate::english::acid_replacement::attach(&mut acid, c, 8);
    let o = &acid.atoms.last().unwrap().id;
    let graph = attach_fragments(&acid, &[o], &[arm], &[0])?;
    let construction = plan_imidate(&graph)?.map(EsterOwnerConstruction::Imidate);
    let selected = construction
        .as_ref()
        .ok_or_else(|| failure("unresolved imidic ester parent"))
        .and_then(|plan| plan.render(NameKind::Preferred));
    let designation = if !parsed.qualified || !unit.syntax_qualified {
        None
    } else if parsed.general || unit.general_form {
        Some(D::GeneralSystematic)
    } else if selected.as_ref().is_ok_and(|n| n.name == name) {
        Some(D::Preferred)
    } else {
        None
    };
    Ok(Some(OwnerSource {
        family: EsterOwnerFamily::Imidate,
        graph,
        construction,
        designation,
        selected,
        section: RULE,
    }))
}
