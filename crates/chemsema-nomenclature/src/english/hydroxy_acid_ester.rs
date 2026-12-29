//! P-65.6.3.3.6. Hydroxy acid esters retain a free acid suffix.
//! The functional-class alternative names the hydroxy compound and
//! the esterifying acid separately, with no assumed ring positions.
use super::ester_assembly::{attach_fragments, EsterComponents};
use super::*;
use crate::chemistry::{functional_occurrences, FunctionalOccurrence as F};
use crate::english::{
    organic_parser as parser,
    plan::{self, GroupRole as Role},
};
const SECTION: &str = "P-65.6.3.3.6";

fn hydroxy_site(g: &ChemicalGraphV1) -> Result<Option<String>, NamingFailure> {
    let facts = functional_occurrences(g).map_err(|m| invalid(&m))?;
    let mut acid = BTreeSet::new();
    for f in &facts {
        match f {
            F::Carboxyl { hydroxy, .. } => {
                acid.insert(hydroxy);
            }
            F::Ester { .. } | F::ChalcogenEster { .. } => return Ok(None),
            _ => (),
        }
    }
    if acid.is_empty() {
        return Ok(None);
    }
    let mut sites = facts.iter().filter_map(|f| match f {
        F::Hydroxy { oxygen, .. } if !acid.contains(oxygen) => Some(oxygen),
        _ => None,
    });
    let Some(oxygen) = sites.next() else {
        return Ok(None);
    };
    for other in sites {
        if ester_assembly::same_rooted_component(g, oxygen, g, other)? {
            continue;
        }

        return Err(NamingFailure::Ambiguous {
            message: "nonequivalent hydroxy sites need an ester assignment".into(),
        });
    }
    Ok(Some(oxygen.clone()))
}

pub(crate) fn name(
    g: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<Option<NamingResult>, NamingFailure> {
    if kind == NameKind::Retained || !closed(g) {
        return Ok(None);
    }
    let facts = functional_occurrences(g).map_err(|m| invalid(&m))?;
    let carboxyls = facts
        .iter()
        .filter_map(|f| match f {
            F::Carboxyl {
                carbon, hydroxy, ..
            } => Some((carbon, hydroxy)),
            _ => None,
        })
        .collect::<Vec<_>>();
    if carboxyls.is_empty() {
        return Ok(None);
    }
    let Some(parts) = EsterComponents::monoester(g, &facts)? else {
        return Ok(None);
    };
    let site = &parts.sites[0];
    if site.acid_component == site.alcohol_component || parts.components.len() != 2 {
        return Ok(None);
    }
    let alcohol_atoms = &parts.components[site.alcohol_component];
    if !carboxyls
        .iter()
        .all(|(carbon, _)| alcohol_atoms.contains(*carbon))
    {
        return Ok(None);
    }
    if kind == NameKind::Preferred {
        return preferred(g).map(Some);
    }
    let hydroxy = parts.alcohol_reference(g, site.alcohol_component)?;
    // Compare possible alcohol attachments before committing to an
    // unlocated functional-class name. The free-acid PIN is independent.
    match hydroxy_site(&hydroxy) {
        Ok(Some(_)) => (),
        Ok(None) | Err(NamingFailure::Ambiguous { .. }) => return Ok(None),
        Err(e) => return Err(e),
    }
    let acid = parts.acid_reference(g, site.acid_component)?;
    let Some(parent) = plan::plan_organic_graph(&hydroxy)?.and_then(|p| p.structure) else {
        return Ok(None);
    };
    let hydroxy_prefix = parent.substituents().iter().any(
        |s| matches!(&s.structure,SubstituentStructure::Hydroxy{oxygen} if *oxygen==site.oxygen),
    ) || parent.groups().iter().any(|a| {
        a.role == Role::HydroxyPrefix
            && matches!(&a.occurrence,F::Hydroxy{oxygen,..} if *oxygen==site.oxygen)
    });
    if !parent
        .groups()
        .iter()
        .any(|a| a.role == Role::PrincipalAcid)
        || !hydroxy_prefix
    {
        return Ok(None);
    }
    let Some(acyl) = plan::plan_organic_graph(&acid)?.and_then(|p| p.structure) else {
        return Ok(None);
    };
    if !acyl.groups().iter().any(|a| {
        a.role == Role::PrincipalAcid
            && matches!(&a.occurrence,F::Carboxyl{carbon,..} if *carbon==site.carbon)
    }) {
        return Ok(None);
    }
    // P-103.2.6: keep the complete retained amino-acid component
    // including N children. Do not request a PIN from a hydrolytic reference.
    let anion=if let Some((word,_))=plan::amido_prefix::retained_amino_carboxylate(&acyl)? {
        word
    } else {
        let acid_name=acyl.render()?.name;
        let Some(stem)=acid_name.strip_suffix("ic acid") else{return Ok(None);};
        format!("{stem}ate")
    };
    let mut n = result(
        format!("{} {anion}", parent.render()?.name),
        kind,
        SECTION,
    );
    n.decisions.push(trace(
        SECTION,
        &format!(
            "connected hydroxy oxygen {} on {} to acyl carbon {}",
            site.oxygen, site.organyl, site.carbon
        ),
    ));
    Ok(Some(n))
}

fn preferred(g: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    let Some(p) = plan::plan_organic_graph(g)?.and_then(|p| p.structure) else {
        return Err(failure("missing mapped acid with ester prefix"));
    };
    if !p.groups().iter().any(|a| a.role == Role::PrincipalAcid)
        || !p.substituents().iter().any(plan::has_ester_prefix)
    {
        return Err(failure(
            "expected a free acid with an attached ester prefix",
        ));
    }
    p.render()
}

pub(in crate::english) fn read(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    let Some((word, anion)) = name.rsplit_once(' ') else {
        return Ok(None);
    };
    if !word.ends_with("ic acid") || !word.contains("hydroxy") || !anion.ends_with("ate") {
        return Ok(None);
    }
    let Some(parsed) = parser::parse_organic_name(word)? else {
        return Ok(None);
    };
    let base = &parsed.graph;
    if !closed(base) {
        return Ok(None);
    }
    let Some(site) = hydroxy_site(base)? else {
        return Ok(None);
    };
    let Some(acyl) = alcohol_polyester::written_anion(anion)? else {
        return Ok(None);
    };
    let graph = attach_fragments(base, &[&site], &[(acyl.graph, acyl.root)], &[0])?;
    let syntax = !parsed.ast.unqualified_syntax
        && acyl.qualified
        && plan::source_parent_path_qualified(base, parsed.ast.carbons);
    let selected = match preferred(&graph) {
        Err(e @ (NamingFailure::Unsupported { .. } | NamingFailure::Unresolved { .. })) => Err(e),
        Err(e) => return Err(e),
        Ok(n) => Ok(n),
    };
    Ok(Some(OwnerSource {
        family: EsterOwnerFamily::HydroxyAcid,
        graph,
        construction: None,
        designation: syntax.then_some(D::GeneralSystematic),
        selected,
        section: SECTION,
    }))
}
