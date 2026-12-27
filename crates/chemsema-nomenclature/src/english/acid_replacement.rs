//! Shared P-65.1.3/.4 carboxylic-acid precedence and physical carbon sites.
use super::plan::ParentFamily as F;
use crate::graph::*;
use crate::{
    NameInput, NameInterpretationContext as Context, NameKind, NameParseResult,
    NamingFailure as Error, NamingLanguage, NamingResult, RuleSetId,
};
fn invalid(m: impl Into<String>) -> Error {
    Error::InvalidInput { message: m.into() }
}
pub(super) enum Position {
    Chain(usize),
    Ring(usize, String),
}
// Only the specified carboxyl is senior. The second site is a private
// acid reference, never another principal suffix or a second molecule.
pub(super) fn position(
    view: &ChemicalGraphV1,
    acid: &str,
    site: &str,
) -> Result<Option<Position>, Error> {
    let carbons = view
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 6)
        .map(|a| a.id.clone())
        .collect::<std::collections::BTreeSet<_>>();
    let n = carbons.len();
    if let Some(path) = super::plan::chain(view, &carbons) {
        if n < 4
            || ![site, acid]
                .iter()
                .all(|id| path[0] == *id || path[n - 1] == *id)
        {
            return Ok(None);
        }
        return Ok(Some(Position::Chain(n)));
    }
    let Some(plan) =
        super::plan::plan_acyl_reference(view, &[acid.to_owned()].into_iter().collect())?
            .and_then(|p| p.structure)
    else {
        return Ok(None);
    };
    if !matches!(
        plan.parent_family(),
        F::BenzoicParent | F::SaturatedCarbonRing
    ) || plan.numbering().len() + 2 != n
    {
        return Ok(None);
    }
    let [group] = plan.substituents() else {
        return Ok(None);
    };
    if group.attachment_atom != site {
        return Ok(None);
    }
    let index = plan
        .numbering()
        .iter()
        .position(|a| a.atom == group.parent_atom)
        .ok_or_else(|| invalid("missing modified acid prefix anchor"))?
        + 1;
    let parent = if plan.parent_family() == F::BenzoicParent {
        "benzoic acid".to_owned()
    } else {
        plan.external_acid_operation("carboxylic acid")?
    };
    Ok(Some(Position::Ring(index, parent)))
}
pub(super) struct PrefixSite {
    pub graph: ChemicalGraphV1,
    pub oxo: String,
    pub qualified: bool,
    pub chain: bool,
}
pub(super) enum Binding {
    External,
    Incorporated,
}
pub(super) fn interpret(
    parent: &str,
    site: usize,
    binding: Binding,
) -> Result<Option<PrefixSite>, Error> {
    let external = matches!(binding, Binding::External);
    use super::organic_parser::{
        OrganicPrefixAst as B, OrganicPrincipalAst as A, interpret_suffix_parent_ast,
        parse_multiplicative_parent_ast,
    };
    // The detached functional group already occupies a carbon position.
    // Count that junction when qualifying the written suffix locant.
    let Some(mut ast) = parse_multiplicative_parent_ast(parent)? else {
        return Ok(None);
    };
    if !ast.prefixes.is_empty()
        || site > ast.carbons
        || !matches!(&ast.principal, A::Acid | A::Polyacid { external: true, .. })
    {
        return Ok(None);
    }
    let chain = ast.family == F::SaturatedCarbonChain;
    let mut qualified = !ast.general_form && !ast.unqualified_syntax;
    if chain {
        if site != ast.carbons || site < if external { 3 } else { 4 } {
            return Ok(None);
        }
    } else if external && matches!(ast.family, F::BenzoicParent | F::SaturatedCarbonRing) {
        if ast.family == F::SaturatedCarbonRing
            && !matches!(&ast.principal,A::Polyacid{locants,..} if locants.as_slice()==[1])
        {
            return Ok(None);
        }
        qualified &= site <= ast.carbons / 2 + 1;
    } else {
        return Ok(None);
    }
    if external {
        ast.prefixes.push(B::Carboxy { locant: site });
    } else {
        ast.prefixes
            .extend([B::Hydroxy { locant: site }, B::Oxo { locant: site }]);
    }
    let (g, group) = interpret_suffix_parent_ast(&ast)?;
    let acid = match group {
        Some(super::organic_parser::OrganicPrincipalGroupAtoms::Acid { carbon, .. }) => carbon,
        Some(super::organic_parser::OrganicPrincipalGroupAtoms::Polyacid { sites })
            if sites.len() == 1 =>
        {
            sites[0].0.clone()
        }
        _ => return Ok(None),
    };
    let mut oxides = g
        .bonds
        .iter()
        .filter(|b| b.kind == BondKind::Double && !b.atoms.contains(&acid))
        .filter_map(|b| {
            b.atoms
                .iter()
                .find(|id| g.atoms.iter().any(|a| &a.id == *id && a.atomic_number == 8))
        });
    let id = oxides
        .next()
        .ok_or_else(|| invalid("missing subordinate double bond"))?
        .clone();
    if oxides.next().is_some() {
        return Err(invalid("ambiguous replacement binding"));
    }
    Ok(Some(PrefixSite {
        graph: g,
        oxo: id,
        qualified,
        chain,
    }))
}
pub(super) struct Source {
    pub graph: ChemicalGraphV1,
    pub qualified: bool,
    pub general: bool,
}
pub(super) fn finish(
    input: &NameInput,
    context: Context,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
    source: Source,
    rule: &str,
    select: fn(&ChemicalGraphV1, NameKind) -> Result<Option<NamingResult>, Error>,
) -> Result<Option<NameParseResult>, Error> {
    let unsupported = |m: &str| Error::Unsupported {
        feature: m.into(),
        rule_area: rule.into(),
    };
    let Source {
        graph: g,
        qualified,
        general,
    } = source;
    if context == Context::Substituent {
        return Err(unsupported("closed acid requires molecular context"));
    }
    g.validate().map_err(invalid)?;
    crate::engine::validate_public_graph_semantics(&g)?;
    use super::general::NameDesignation as D;
    let selected = select(&g, NameKind::Preferred)
        .and_then(|p| p.ok_or_else(|| unsupported("modified acid parent selection unavailable")));
    let designation = if !qualified {
        None
    } else if general {
        Some(D::GeneralSystematic)
    } else if selected.as_ref().is_ok_and(|n| n.name == input.name) {
        // Qualification concerns this spelling. The graph has already
        // been constructed independently, including for other locants.
        Some(D::Preferred)
    } else {
        None
    };
    let mut proof = crate::name_analysis::NameEvidence::from_selection(
        &input.name,
        designation,
        Some(false),
        &selected,
        rule,
    );
    proof.supplied.qualification_issue = selected.as_ref().err().cloned();
    proof.supplied.check(input.kind)?;
    *evidence = Some(proof);
    let (canonical_name, kind, decisions, warnings) = selected.map_or_else(
        |err| {
            (
                input.name.clone(),
                NameKind::Systematic,
                vec![],
                vec![format!("{err:?}")],
            )
        },
        |n| (n.name, n.kind, n.decisions, n.warnings),
    );
    Ok(Some(NameParseResult {
        graph: g,
        canonical_name,
        kind,
        decisions,
        warnings,
        language: NamingLanguage::English,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
    }))
}

pub(super) fn remove_terminal(g: &mut ChemicalGraphV1, id: &str) {
    g.atoms.retain(|a| a.id != id);
    g.bonds.retain(|b| !b.atoms.iter().any(|x| x == id));
    g.components[0].atoms.retain(|x| x != id);
}
pub(super) fn attach(g: &mut ChemicalGraphV1, root: &str, z: u8) -> String {
    let id = (0..)
        .map(|i| format!("replacement-child-{i}"))
        .find(|id| g.atoms.iter().all(|a| a.id != *id))
        .unwrap();
    let bond = (0..)
        .map(|i| format!("replacement-link-{i}"))
        .find(|id| g.bonds.iter().all(|b| b.id != *id))
        .unwrap();
    g.atoms.push(AtomV1 {
        id: id.clone(),
        atomic_number: z,
        implicit_hydrogens: if z == 8 { 1 } else { 2 },
        formal_charge: 0,
        isotope: None,
        radical: RadicalState::None,
    });
    g.bonds.push(BondV1 {
        id: bond,
        atoms: [root.into(), id.clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    g.components[0].atoms.push(id.clone());
    id
}
