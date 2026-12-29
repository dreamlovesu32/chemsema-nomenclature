//! P-62.2.1-.2. Separate each principal nitrogen before applying P-21.
//! The source carries its own suffix site and ligand grammar.
use super::{
    acid_replacement, alkane, amine_parser, amine_plan,
    ester_owner::{closed, ester_assembly::Builder},
    general::NameDesignation as D,
    naphthalene::neighbors,
    parent_hydrides as hydride, plan,
};
use crate::{
    NameInput, NameKind, NameParseResult, NamingFailure as E, NamingLanguage, NamingResult,
    RuleDecision, RuleSetId, graph::*,
};
fn invalid(msg: impl Into<String>) -> E {
    E::InvalidInput {
        message: msg.into(),
    }
}
fn pending(msg: &str) -> E {
    E::Unresolved {
        rule_area: "P-51.4.1/P-62.2.1".into(),
        message: msg.into(),
        causes: vec![],
    }
}
fn trace(section: &str, msg: &str) -> RuleDecision {
    RuleDecision {
        rule_id: format!(
            "en.iupac2013.{}",
            match section {
                "P-12.2" => "p12.2".into(),
                "P-21.2.3" => "p21.2.3".into(),
                _ => section.to_ascii_lowercase(),
            }
        ),
        source_section: section.into(),
        summary: msg.into(),
    }
}
enum Carrier {
    // Symmetric N-silyl substitution on a silane parent.
    Silyl(usize),
    // Three equal straight-chain ligands saturate all other silicon sites.
    Trialkyl(usize),
    // Canonical skeleton numbering precedes suffix locants.
    Replacement { stem: String, site: usize },
}
fn trialkyl_prefix(n: usize, omit: bool) -> Result<String, E> {
    let root =
        alkane::alkane_root(n).ok_or_else(|| pending("silicon ligand outside alkane range"))?;
    let units = [(
        (format!("{root}yl"), false, false),
        vec![super::fundamentals::Locant::Arabic(1); 3],
    )]
    .into_iter()
    .collect();
    Ok(plan::MappedNamePlan::typed_prefix_units(units, omit)?
        .remove(0)
        .1)
}
impl Carrier {
    fn render(&self) -> Result<NamingResult, E> {
        let (name, kind, decisions) = match self {
            Self::Silyl(count) => {
                let prefix = match count {
                    1 => "",
                    2 => "N-silyl",
                    3 => "N,N-disilyl",
                    _ => return Err(invalid("invalid silyl count")),
                };
                let section = if *count == 1 { "P-62.2.1" } else { "P-62.2.2" };
                (
                    format!("{prefix}silanamine"),
                    NameKind::Systematic,
                    vec![
                        trace(
                            section,
                            "assigned one silicon to the parent and the remaining silicon ligands to N",
                        ),
                        trace(
                            "P-12.2",
                            "carbon-free silicon amine derived from a preselected hydride",
                        ),
                    ],
                )
            }
            Self::Trialkyl(n) => (
                format!("{}silanamine", trialkyl_prefix(*n, false)?),
                NameKind::Preferred,
                vec![trace(
                    "P-62.2.1",
                    "located all three identical carbon ligands at silicon and retained NH2 as suffix per P-62.2.1.3 example 2",
                )],
            ),
            Self::Replacement { stem, site } => (
                format!("{stem}-{site}-amine"),
                NameKind::Preferred,
                vec![
                    trace(
                        "P-62.2.1",
                        "retained the primary amino suffix outside the numbered replacement chain",
                    ),
                    trace(
                        "P-51.4.1",
                        "counted only isolated internal heterounits after removing the suffix",
                    ),
                    trace(
                        "P-21.2.3",
                        "P-21.2.3.2 compared both skeleton numberings before assigning the suffix locant",
                    ),
                ],
            ),
        };
        Ok(NamingResult {
            name,
            kind,
            decisions,
            language: NamingLanguage::English,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            warnings: vec![],
        })
    }
}
fn trialkyl(g: &ChemicalGraphV1, si: &str, nitrogen: &str) -> Option<usize> {
    let mut arms = vec![];
    for (id, _) in neighbors(g, si).filter(|(id, _)| *id != nitrogen) {
        let (mut prev, mut at, mut n) = (si, id, 0);
        loop {
            let a = g.atoms.iter().find(|a| a.id == at)?;
            if a.atomic_number != 6 {
                return None;
            }
            n += 1;
            let mut next = neighbors(g, at).filter(|(id, _)| *id != prev);
            match (a.implicit_hydrogens, next.next(), next.next()) {
                (3, None, None) => break,
                (2, Some((id, _)), None) => {
                    prev = at;
                    at = id
                }
                _ => return None,
            }
        }
        arms.push(n);
    }
    match arms[..] {
        [a, b, c] if a == b && b == c && 3 * a + 2 == g.atoms.len() => Some(a),
        _ => None,
    }
}
fn select(g: &ChemicalGraphV1) -> Result<Option<Carrier>, E> {
    if !g.atoms.iter().any(|a| a.atomic_number == 14)
        || g.atoms.iter().filter(|a| a.atomic_number == 7).count() != 1
        || !g
            .atoms
            .iter()
            .all(|a| matches!(a.atomic_number, 6 | 7 | 8 | 14 | 16))
        || g.bonds.len() + 1 != g.atoms.len()
        || g.bonds.iter().any(|b| b.kind != BondKind::Single)
        || !closed(g)
    {
        return Ok(None);
    }
    plan::check_mapped_atom_budget(g.atoms.len())?;
    let nitrogen = &g.atoms.iter().find(|a| a.atomic_number == 7).unwrap().id;
    let around: Vec<_> = neighbors(g, nitrogen).map(|(id, _)| id).collect();
    if (1..=3).contains(&around.len())
        && around.len() + 1 == g.atoms.len()
        && g.atoms
            .iter()
            .filter(|a| a.id != *nitrogen)
            .all(|a| a.atomic_number == 14 && a.implicit_hydrogens == 3)
    {
        return Ok(Some(Carrier::Silyl(around.len())));
    }
    let [root] = around[..] else { return Ok(None) };
    let anchor = g.atoms.iter().find(|a| a.id == root).unwrap();
    if anchor.atomic_number == 14 && anchor.implicit_hydrogens == 0 {
        return Ok(trialkyl(g, root, nitrogen).map(Carrier::Trialkyl));
    }
    if anchor.atomic_number != 6 {
        return Ok(None);
    }
    let mut parent = g.clone();
    acid_replacement::remove_terminal(&mut parent, nitrogen);
    let suffix = parent.atoms.iter().position(|a| a.id == root).unwrap();
    parent.atoms[suffix].implicit_hydrogens += 1;
    if parent
        .atoms
        .iter()
        .any(|a| neighbors(&parent, &a.id).count() > 2)
    {
        return Ok(None);
    }
    // No adjacent heteroatoms or terminal O/S groups in this domain.
    if parent
        .atoms
        .iter()
        .filter(|a| a.atomic_number != 6)
        .any(|a| {
            let adj: Vec<_> = neighbors(&parent, &a.id).collect();
            adj.len() != 2
                || adj.iter().any(|(id, _)| {
                    !parent
                        .atoms
                        .iter()
                        .any(|b| b.id == *id && b.atomic_number == 6)
                })
        })
    {
        return Ok(None);
    }
    if !hydride::has_minimum_replacement_heteroatoms(&parent) {
        if hydride::has_minimum_replacement_heteroatoms(g) {
            return Err(pending(
                "the principal amino group cannot supply the fourth replacement unit",
            ));
        }
        return Ok(None);
    }
    let (base, site) = hydride::numbered_replacement_parent(&parent, suffix).map_err(invalid)?;
    let stem = base
        .strip_suffix('e')
        .ok_or_else(|| pending("replacement stem elision"))?
        .to_owned();
    Ok(Some(Carrier::Replacement { stem, site }))
}
pub(crate) fn name(g: &ChemicalGraphV1) -> Result<Option<NamingResult>, E> {
    select(g)?.map(|plan| plan.render()).transpose()
}
fn build_silyl(count: usize) -> Result<ChemicalGraphV1, E> {
    let mut b = Builder::default();
    let si = b.add(14, 3);
    let n = b.add(7, 2);
    b.join(si, n, BondKind::Single);
    let mut g = b.finish()?;
    let id = g.atoms[n].id.clone();
    amine_plan::append_n_children(
        &mut g,
        &id,
        &vec![amine_parser::AmineNSubstituentAst::Silyl; count - 1],
        0,
    )?;
    Ok(g)
}
fn build_trialkyl(n: usize) -> Result<ChemicalGraphV1, E> {
    plan::check_mapped_atom_budget(2 + 3 * n)?;
    let mut b = Builder::default();
    let si = b.add(14, 0);
    let nitrogen = b.add(7, 2);
    b.join(si, nitrogen, BondKind::Single);
    for _ in 0..3 {
        let mut tip = si;
        for i in 0..n {
            let c = b.add(6, 2 + u8::from(i + 1 == n));
            b.join(tip, c, BondKind::Single);
            tip = c;
        }
    }
    b.finish()
}
fn substituted_silane(word: &str) -> Option<usize> {
    if word == "silanamine" {
        return Some(1);
    }
    if !word.ends_with("silanamine") || !word.starts_with("N") {
        return None;
    }
    let units = amine_parser::n_units(word).ok()?;
    if units.tail != "silanamine"
        || !units.carbon_prefixes.is_empty()
        || !units.syntax_qualified
        || units.general_form
        || !(1..=2).contains(&units.nodes.len())
        || !units
            .nodes
            .iter()
            .all(|u| matches!(u, amine_parser::AmineNSubstituentAst::Silyl))
    {
        return None;
    }
    Some(units.nodes.len() + 1)
}
pub(super) fn preselected(word: &str) -> bool {
    substituted_silane(word).is_some()
}
fn interpret(word: &str) -> Result<Option<(ChemicalGraphV1, bool)>, E> {
    if !(word.contains("sila") || word.contains("silyl")) {
        return Ok(None);
    }
    if let Some(n) = substituted_silane(word) {
        return Ok(Some((build_silyl(n)?, false)));
    }
    let alt = word
        .strip_suffix("azane")
        .or_else(|| word.strip_suffix("amine"))
        .and_then(|w| {
            w.strip_prefix('(')
                .and_then(|x| x.strip_suffix(')'))
                .or_else(|| w.strip_prefix('[').and_then(|x| x.strip_suffix(']')))
        });
    if let Some(stem) = word
        .strip_suffix("silylazane")
        .or_else(|| alt.and_then(|w| w.strip_suffix("silyl")))
    {
        if matches!(stem, "di" | "tri") {
            return Ok(Some((build_silyl(if stem == "di" { 2 } else { 3 })?, true)));
        }
    }
    let trialkyl = alt.and_then(|s| s.strip_suffix("silyl")).or_else(|| {
        word.strip_suffix("silanamine")
            .and_then(|s| s.strip_prefix("1,1,1-"))
    });
    if let Some(root) = trialkyl
        .and_then(|s| s.strip_prefix("tri"))
        .map(|s| {
            s.strip_prefix('(')
                .and_then(|v| v.strip_suffix(')'))
                .unwrap_or(s)
        })
        .and_then(|s| s.strip_suffix("yl"))
        .and_then(alkane::parse_alkane_root)
    {
        if trialkyl_prefix(root, true)? != trialkyl.unwrap() {
            return Err(invalid("ambiguous repeated silicon ligand"));
        }
        return Ok(Some((build_trialkyl(root)?, alt.is_some())));
    }
    let Some((stem, loc)) = word
        .strip_suffix("-amine")
        .or_else(|| alt.and_then(|a| a.strip_suffix("-yl")))
        .and_then(|s| s.rsplit_once('-'))
    else {
        return Ok(None);
    };
    if !stem.contains("sila")
        || !stem.ends_with("an")
        || !stem.starts_with(|c: char| c.is_ascii_digit())
    {
        return Ok(None);
    }
    let Ok(site) = loc.parse::<usize>() else {
        return Ok(None);
    };
    let Some(mut g) = hydride::read_replacement_chain(&format!("{stem}e")).map_err(invalid)? else {
        return Ok(None);
    };
    plan::check_mapped_atom_budget(g.atoms.len() + 1)?;
    let Some(anchor) = site.checked_sub(1).and_then(|i| g.atoms.get_mut(i)) else {
        return Err(invalid("suffix locant outside replacement skeleton"));
    };
    if anchor.atomic_number != 6 || anchor.implicit_hydrogens == 0 {
        return Ok(None);
    }
    anchor.implicit_hydrogens -= 1;
    let id = anchor.id.clone();
    acid_replacement::attach(&mut g, &id, 7);
    Ok(Some((g, alt.is_some())))
}
pub(crate) fn parse_public(
    input: &NameInput,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<NameParseResult>, E> {
    let Some((g, general)) = interpret(&input.name)? else {
        return Ok(None);
    };
    crate::engine::validate_public_graph_semantics(&g)?;
    let Some(plan) = select(&g)? else {
        return Ok(None);
    };
    let selected = plan.render()?;
    let d = if general {
        let group = match &plan {
            Carrier::Trialkyl(n) => format!("{}silyl", trialkyl_prefix(*n, true)?),
            Carrier::Replacement { stem, site } => format!("{stem}-{site}-yl"),
            Carrier::Silyl(n) => format!(
                "{}silyl",
                super::fundamentals::basic_numerical_term(*n).map_err(invalid)?
            ),
        };
        let framed = plan::enclose_derived_residue(&group);
        let azane = if matches!(plan, Carrier::Silyl(_)) {
            format!("{group}azane")
        } else {
            format!("{framed}azane")
        };
        (input.name == azane || input.name == format!("{framed}amine"))
            .then_some(D::GeneralSystematic)
    } else if selected.name != input.name {
        None
    } else if matches!(plan, Carrier::Silyl(_)) {
        Some(D::Preselected)
    } else {
        Some(D::Preferred)
    };
    let proof = crate::name_analysis::NameEvidence::from_selection(
        &input.name,
        d,
        Some(false),
        &Ok(selected.clone()),
        "P-62.2.1/P-62.2.2/P-51.4.1",
    );
    proof.supplied.check(input.kind)?;
    *evidence = Some(proof);
    Ok(Some(NameParseResult {
        graph: g,
        canonical_name: selected.name,
        kind: selected.kind,
        decisions: selected.decisions,
        warnings: selected.warnings,
        language: selected.language,
        rule_set: selected.rule_set,
    }))
}
