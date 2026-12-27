//! P-66.5.4.1-.2/P-41: the zwitterionic class outranks a neutral ester.
//! The deoxygenated nitrile is only a connectivity reference. Requiring
//! its ordinary PIN would instead select the ester on the same skeleton.
use super::{
    NITRILE_CHALCOGENIDES, attach_nitrile_chalcogenide, generated_special_nitrile_result, invalid,
    split_complete_nitrile_chalcogenide,
};
use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingResult,
    chemistry::{self, FunctionalOccurrence as F},
    english::{
        general::NameDesignation as D,
        naphthalene::neighbors,
        organic_parser::{
            self as grammar, MononuclearSubstituentAst as Unit, OrganicPrefixAst as P,
            OrganicPrincipalAst as A,
        },
        plan::{self, SubstituentStructure as S, ester_prefix},
    },
    graph::BondKind,
};
use std::collections::BTreeSet;
const SALT: &str = "P-66.5.4.2/P-41/P-65.6.2";
const SECTION: &str = "P-66.5.4.2/P-66.5.4.1/P-41/P-65.6.3.2.3";
pub(crate) fn name(g: &ChemicalGraphV1) -> Result<Option<NamingResult>, NamingFailure> {
    if !g
        .atoms
        .iter()
        .any(|a| a.atomic_number == 7 && a.formal_charge == 1)
        || !g
            .atoms
            .iter()
            .any(|a| a.atomic_number == 8 && a.formal_charge == 0)
        || g.atoms.iter().any(|a| a.isotope.is_some())
        || !g.stereo.is_empty()
        || g.components.iter().any(|c| c.count != 1)
        || g.components.len() > 2
        || !g.free_valence_topology().map_err(invalid)?.sites.is_empty()
    {
        return Ok(None);
    }
    let Some((base, class)) = split_complete_nitrile_chalcogenide(g)? else {
        return Ok(None);
    };
    if base.components.len() == 2 {
        return salt(&base, class);
    }
    let Some(ring) = chemistry::benzene_core_atoms(&base).map_err(invalid)? else {
        return Ok(None);
    };
    let facts = chemistry::functional_occurrences(&base).map_err(invalid)?;
    let nitriles = facts
        .iter()
        .filter_map(|f| {
            if let F::Nitrile { carbon, nitrogen } = f {
                Some((carbon, nitrogen))
            } else {
                None
            }
        })
        .collect::<Vec<_>>();
    let esters = facts
        .iter()
        .filter_map(|f| {
            if let F::Ester {
                carbon,
                oxo,
                oxygen,
                organyl,
            } = f
            {
                Some((carbon, oxo, oxygen, organyl))
            } else {
                None
            }
        })
        .collect::<Vec<_>>();
    let ([(c, n)], [(acyl, oxo, oxygen, root)]) = (nitriles.as_slice(), esters.as_slice()) else {
        return Ok(None);
    };
    let port = |carbon: &str| {
        neighbors(&base, carbon)
            .find(|(a, k)| *k == BondKind::Single && ring.contains(*a))
            .map(|p| p.0.to_owned())
    };
    let (Some(start), Some(site)) = (port(c), port(acyl)) else {
        return Ok(None);
    };
    let Some(path) = plan::benzene_cycle(&base, &ring, &start) else {
        return Ok(None);
    };
    let Some(j) = path.iter().position(|x| x == &site) else {
        return Ok(None);
    };
    if j == 0 {
        return Ok(None);
    }
    let allowed = base
        .atoms
        .iter()
        .filter(|a| !ring.contains(&a.id) && a.id != **c && a.id != **n)
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    let Some((ids, S::Alkoxycarbonyl { child, .. })) =
        ester_prefix::alkoxycarbonyl(&base, acyl, oxo, oxygen, root, &allowed, 0)?
    else {
        return Ok(None);
    };
    if ids != allowed
        || !matches!(&child.structure,S::Hydrocarbyl{branches,parent_multiple_bonds,atoms,..} if branches.is_empty()&&parent_multiple_bonds.is_empty()&&atoms.first()==Some(*root))
    {
        return Ok(None);
    }
    let word = plan::residue_branch_word(&plan::SubstituentAttachment {
        parent_atom: site.clone(),
        attachment_atom: (*acyl).clone(),
        structure: S::Alkoxycarbonyl {
            carbon: (*acyl).clone(),
            oxo: (*oxo).clone(),
            oxygen: (*oxygen).clone(),
            child,
        },
    })?;
    let loc = 1 + j.min(6 - j);
    let text = format!("{loc}-({word})benzonitrile {class}");
    Ok(Some(generated_special_nitrile_result(
        &text,
        SECTION,
        "zwitterion-before-ester",
        &format!(
            "Retained charged C≡N–X on ring site {start}, ester carbonyl {acyl} on {site}, nitrile N {n}"
        ),
    )))
}

pub(super) fn source(name: &str) -> Result<Option<(ChemicalGraphV1, Option<D>)>, NamingFailure> {
    if name.ends_with("benzoate") {
        return salt_source(name);
    }
    let Some((base, class)) = name.rsplit_once(' ') else {
        return Ok(None);
    };
    if !base.ends_with("benzonitrile") || !base.contains("oxycarbonyl") {
        return Ok(None);
    }
    let Some(&(z, _)) = NITRILE_CHALCOGENIDES.iter().find(|x| x.1 == class) else {
        return Ok(None);
    };
    let Some(ast) = grammar::parse_organic_ast(base)? else {
        return Ok(None);
    };
    if ast.family != plan::ParentFamily::BenzeneParent
        || !matches!(&ast.principal,A::ExternalNitrile{locants} if locants==&[1])
    {
        return Ok(None);
    }
    let [P::Alkoxycarbonyl { locant, unit, .. }] = ast.prefixes.as_slice() else {
        return Ok(None);
    };
    if !matches!(unit.as_ref(),Unit::Hydrocarbyl{attachment_locant:1,parent_multiple_bonds,prefixes,order:crate::graph::FreeValenceOrderV1::Single,..} if parent_multiple_bonds.is_empty()&&prefixes.is_empty())
    {
        return Ok(None);
    }
    let (neutral, _) = grammar::interpret_suffix_parent_ast(&ast)?;
    let Some(g) = attach_nitrile_chalcogenide(neutral, z)? else {
        return Ok(None);
    };
    let d = (!ast.unqualified_syntax && (2..=4).contains(locant)).then_some(if ast.general_form {
        D::GeneralSystematic
    } else {
        D::Preferred
    });
    Ok(Some((g, d)))
}
pub(crate) fn parse(
    input: &crate::NameInput,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<crate::NameParseResult>, NamingFailure> {
    let Some((graph, d)) = source(&input.name)? else {
        return Ok(None);
    };
    let selected = name(&graph).and_then(|x| {
        x.ok_or_else(|| super::unsupported("nitrile chalcogenide parent unresolved"))
    });
    let proof = crate::name_analysis::NameEvidence::from_selection(
        &input.name,
        d,
        Some(false),
        &selected,
        if graph.components.len() == 2 {
            SALT
        } else {
            SECTION
        },
    );
    *evidence = Some(proof);
    if input
        .kind
        .is_some_and(|k| !d.is_some_and(|v| v.satisfies(k)))
    {
        return Err(super::unsupported(
            "nitrile chalcogenide source does not satisfy the requested qualification",
        ));
    }
    let (canonical_name, kind, decisions, warnings) = match selected {
        Ok(n) => (n.name, n.kind, n.decisions, n.warnings),
        Err(e) => (
            input.name.clone(),
            NameKind::Systematic,
            vec![],
            vec![format!("unavailable selection {e:?}")],
        ),
    };
    Ok(Some(crate::NameParseResult {
        graph,
        canonical_name,
        kind,
        decisions,
        warnings,
        language: crate::NamingLanguage::English,
        rule_set: crate::RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
    }))
}

// P-66.5.4.2: for a salt the charged benzoate remains senior.
// Use its independently mapped ionic parent with the actual ring-bound
// carbon of the temporary CN site. No generation of positional isomers.
fn salt(base: &ChemicalGraphV1, class: &str) -> Result<Option<NamingResult>, NamingFailure> {
    use crate::english::ionic_plan;
    if class != "oxide"
        || base.components.len() != 2
        || base.components.iter().any(|c| c.count != 1)
        || base.atoms.len() != 12
    {
        return Ok(None);
    }
    let Some(p) = ionic_plan::plan_ionic_graph(base)? else {
        return Ok(None);
    };
    let [id] = p.cation_atoms() else {
        return Ok(None);
    };
    let Some(z) = base
        .atoms
        .iter()
        .find(|a| a.id == *id && a.formal_charge == 1 && a.implicit_hydrogens == 0)
        .map(|a| a.atomic_number)
    else {
        return Ok(None);
    };
    let Some(&(_, _, word)) = ionic_plan::CATIONS
        .iter()
        .find(|(a, q, _)| *a == z && *q == 1 && z != 7)
    else {
        return Ok(None);
    };
    let Some(parent) = p.components().iter().find_map(|c| c.organic_plan()) else {
        return Ok(None);
    };
    if parent.parent_family() != plan::ParentFamily::BenzoicParent || !p.is_acid() {
        return Ok(None);
    }
    let [sub] = parent.substituents() else {
        return Ok(None);
    };
    let S::Cyano { carbon, nitrogen } = &sub.structure else {
        return Ok(None);
    };
    let Some(i) = parent
        .numbering()
        .iter()
        .position(|a| a.atom == sub.parent_atom)
    else {
        return Ok(None);
    };
    if !(1..=3).contains(&i) {
        return Ok(None);
    }
    Ok(Some(generated_special_nitrile_result(
        &format!("{word} {}-[(oxo-λ5-azanylidyne)methyl]benzoate", i + 1),
        SALT,
        "generated-lambda-oxo-prefix-benzoate-salt",
        &format!(
            "Senior carboxylate with counterion {id}, attached nitrile oxide C {carbon} and N {nitrogen} at {}",
            sub.parent_atom
        ),
    )))
}
fn salt_source(text: &str) -> Result<Option<(ChemicalGraphV1, Option<D>)>, NamingFailure> {
    use crate::english::ionic_plan;
    let Some((word, pos)) = text
        .strip_suffix("-[(oxo-λ5-azanylidyne)methyl]benzoate")
        .and_then(|s| s.split_once(' '))
    else {
        return Ok(None);
    };
    if !ionic_plan::CATIONS
        .iter()
        .any(|&(z, q, w)| w == word && q == 1 && z != 7)
    {
        return Ok(None);
    }
    if !matches!(pos, "2" | "3" | "4" | "5" | "6") {
        return Err(invalid("expected a single benzoate carbon position"));
    }
    let Some(parsed) = ionic_plan::parse_ionic_name(&format!("{word} {pos}-cyanobenzoate"))? else {
        return Ok(None);
    };
    let Some(g) = attach_nitrile_chalcogenide(parsed.graph, 8)? else {
        return Ok(None);
    };
    let qualified = parsed.whole_syntax_qualified
        && !parsed.precursor_ast.unqualified_syntax
        && matches!(pos, "2" | "3" | "4");
    Ok(Some((g, qualified.then_some(D::Preferred))))
}
