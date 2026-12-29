//! P-65.7.6 di- and polyanhydrides.
//! Carbon-chain acid residues use the shared port and parent plans.
//! Remaining heteroacid and fused operations retain their legacy sources.

use crate::graph::ChemicalGraphV1;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P6576ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    AcidSenior,
    SequentialDianhydride,
    LinearSubstitutive,
    LinearSequential,
    PolybasicResidue,
    IdenticalChalcogen,
    MixedChalcogen,
    CarbonylReplacement,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-65.7.6.1: a senior acid function prevents anhydride-class PIN selection.
    pin(
        "bis(acetyloxy)borinic acid",
        "CC(=O)OB(O)OC(=O)C",
        Method::AcidSenior,
    ),
    general(
        "acetic boric dianhydride",
        "CC(=O)OB(O)OC(=O)C",
        Method::SequentialDianhydride,
    ),
    pin(
        "acetic methanedisulfonic propanoic dianhydride",
        "CC(=O)OS(=O)(=O)CS(=O)(=O)OC(=O)CC",
        Method::SequentialDianhydride,
    ),
    pin(
        "acetic butanedioic [(acetyloxy)sulfonyl]methanesulfonic dianhydride",
        "CC(=O)OC(=O)CCC(=O)OS(=O)(=O)CS(=O)(=O)OC(=O)C",
        Method::LinearSubstitutive,
    ),
    general(
        "acetic butanedioic methanedisulfonic acetic trianhydride",
        "CC(=O)OC(=O)CCC(=O)OS(=O)(=O)CS(=O)(=O)OC(=O)C",
        Method::LinearSequential,
    ),
    // P-65.7.6.3: monobasic residues precede the polybasic residue.
    pin(
        "3,6-diacetic 2-propanoic naphthalene-2,3,6-tricarboxylic trianhydride",
        "CC(=O)OC(=O)c1c(C(=O)OC(=O)CC)cc2ccc(C(=O)OC(=O)C)cc2c1",
        Method::PolybasicResidue,
    ),
    pin(
        "6-acetic 3-[4-(acetyloxy)-2-methyl-4-oxobutanoic] 2-propanoic naphthalene-2,3,6-tricarboxylic trianhydride",
        "CC(=O)OC(=O)c1ccc2cc(C(=O)OC(=O)CC)c(C(=O)OC(=O)C(C)CC(=O)OC(=O)C)cc2c1",
        Method::PolybasicResidue,
    ),
    pin(
        "P,P′-diacetic P,P′-dipropanoic (ethane-1,2-diyl)bis(phosphonic) tetraanhydride",
        "CC(=O)OP(=O)(CCP(=O)(OC(=O)C)OC(=O)CC)OC(=O)CC",
        Method::PolybasicResidue,
    ),
    pin(
        "3,6-diacetic 2-propanoic 8-[2-(acetyloxy)-2-oxoethyl]naphthalene-2,3,6-tricarboxylic trianhydride",
        "CC(=O)OC(=O)c1c(C(=O)OC(=O)CC)cc2c(CC(=O)OC(=O)C)cc(C(=O)OC(=O)C)cc2c1",
        Method::PolybasicResidue,
    ),
    pin(
        "5-(acetyloxy)-5-oxopentanoic 6-(butanoyloxy)-6-oxohexanoic 4-oxo-4-(propanoyloxy)butanoic phosphoric trianhydride",
        "O=P(OC(=O)CCCC(=O)OC(=O)C)(OC(=O)CCCCC(=O)OC(=O)CCC)OC(=O)CCC(=O)OC(=O)CC",
        Method::PolybasicResidue,
    ),
    // P-65.7.6.4.1: identical sulfur junctions take multiplicative class names.
    pin(
        "diacetic methanedisulfonic bis(thioanhydride)",
        "CC(=O)SS(=O)(=O)CS(=O)(=O)SC(=O)C",
        Method::IdenticalChalcogen,
    ),
    // P-65.7.6.4.2: O > S > Se > Te chooses the senior anhydride basis.
    pin(
        "acetic 5-(acetylsulfanyl)-5-oxopentanoic anhydride",
        "CC(=O)OC(=O)CCCC(=O)SC(=O)C",
        Method::MixedChalcogen,
    ),
    pin(
        "3,6-diacetic 2-propanoic naphthalene-2,3,6-tricarboxylic tris(thioanhydride)",
        "CC(=O)SC(=O)c1c(C(=O)SC(=O)CC)cc2ccc(C(=O)SC(=O)C)cc2c1",
        Method::MixedChalcogen,
    ),
    pin(
        "acetic 3-[(acetylsulfanyl)carbonyl]naphthalene-2-carboxylic anhydride",
        "CC(=O)SC(=O)c1c(C(=O)OC(=O)C)cc2ccccc2c1",
        Method::MixedChalcogen,
    ),
    pin(
        "acetic 1-[3-(acetylsulfanyl)-3-oxopropyl]naphthalene-2-carboxylic anhydride",
        "CC(=O)SC(=O)CCc1c(C(=O)OC(=O)C)ccc2ccccc12",
        Method::MixedChalcogen,
    ),
    // P-65.7.6.4.3: carbonyl O -> S changes the acid/acyl component itself.
    pin(
        "acetic butanedioic ethanethioic dianhydride",
        "CC(=S)OC(=O)CCC(=O)OC(=O)C",
        Method::CarbonylReplacement,
    ),
    pin(
        "diacetic butanebis(thioic) dianhydride",
        "CC(=O)OC(=S)CCC(=S)OC(=O)C",
        Method::CarbonylReplacement,
    ),
    pin(
        "acetic 4-[(ethanethioyl)sulfanyl]-4-sulfanylidenebutanethioic anhydride",
        "CC(=S)SC(=S)CCC(=S)OC(=O)C",
        Method::CarbonylReplacement,
    ),
    pin(
        "acetic butanedioic 4-oxo-4-(propanoylsulfanyl)butanoic dianhydride",
        "CC(=O)OC(=O)CCC(=O)OC(=O)CCC(=O)SC(=O)CC",
        Method::CarbonylReplacement,
    ),
];

const fn pin(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Preferred,
        smiles,
        method,
    }
}

const fn general(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Systematic,
        smiles,
        method,
    }
}

use super::ester_owner::ester_assembly::{
    AcidParentCandidate, DiacidChoice, EsterComponents, allocate, decide_diacid, fragment,
    same_rooted_component,
};
use super::p65_anhydrides_simple::acid_plan;
use super::preferred::compare_iupac_alphanumerical_names as compare;
use std::collections::{BTreeMap, BTreeSet};

fn stem(word: &str) -> Result<&str, NamingFailure> {
    word.strip_suffix(" acid")
        .ok_or_else(|| unsupported("acid component requires its suffix"))
}

// P-65.7.6.1-.2. Removing the oxygen vertices of a linear
// anhydride leaves two monobasic ends and one or more dibasic
// references. Only the selected diacid gives the two PIN ports.
pub(super) fn from_ports(
    g: &ChemicalGraphV1,
    parts: &EsterComponents,
    kind: NameKind,
) -> Result<Option<NamingResult>, NamingFailure> {
    use super::plan::ParentFamily as Family;
    let mut components = BTreeMap::<usize, Vec<_>>::new();
    for port in &parts.sites {
        components
            .entry(port.acid_component)
            .or_default()
            .push(port);
    }
    if components.values().filter(|ports| ports.len() == 1).count() != 2
        || components.values().any(|ports| ports.len() > 2)
    {
        return Ok(None);
    }
    let mut candidates = Vec::new();
    let mut plans = BTreeMap::new();
    for (&i, ports) in components.iter().filter(|(_, p)| p.len() == 2) {
        let view = parts.acid_reference(g, i)?;
        let sites = ports
            .iter()
            .map(|p| (p.carbon.as_str(), p.oxygen.as_str()))
            .collect::<Vec<_>>();
        let Some(parent) = acid_plan(&view, &sites)? else {
            return Ok(None);
        };
        if !matches!(
            parent.parent_family(),
            Family::SaturatedCarbonChain | Family::UnsaturatedCarbonChain
        ) {
            return Ok(None);
        }
        let Some(c) = AcidParentCandidate::from_parent(i, &parent, [sites[0].0, sites[1].0])? else {
            return Ok(None);
        };
        candidates.push(c);
        plans.insert(i, parent);
    }
    if candidates.is_empty() {
        return Ok(None);
    }
    if candidates.len() > 2 {
        return Err(unsupported(
            "longer sequential polyacid paths require additional substituted acid levels",
        ));
    }
    if kind != NameKind::Preferred && (candidates.len() != 2 || kind != NameKind::Systematic) {
        return Ok(None);
    }
    let mut ends = Vec::new();
    for (&i, ports) in components.iter().filter(|(_, p)| p.len() == 1) {
        let view = parts.acid_reference(g, i)?;
        let Some(end) = acid_plan(&view, &[(&ports[0].carbon, &ports[0].oxygen)])? else {
            return Ok(None);
        };
        ends.push((ports[0], end));
    }
    let normalized = |i: usize| {
        crate::chemistry::normalized_benzene_representation(ends[i].1.graph()).map_err(invalid)
    };
    let equal_ends = normalized(0)?
        .is_isomorphic_to(&normalized(1)?)
        .map_err(invalid)?;
    let mut symmetric_interiors = true;
    for (&i, p) in &plans {
        let ports = &components[&i];
        if !same_rooted_component(p.graph(), &ports[0].carbon, p.graph(), &ports[1].carbon)? {
            symmetric_interiors = false;
        }
    }
    if plans.len() == 2
        && symmetric_interiors
        && plans.values().all(|p| p.substituents().is_empty())
        && kind == NameKind::Systematic
    {
        let mut sides = Vec::new();
        for (port, end) in &ends {
            let Some((_, neighbor)) = plans
                .iter()
                .find(|(i, _)| components[i].iter().any(|p| p.oxygen == port.oxygen))
            else {
                return Ok(None);
            };
            let t = end.render()?;
            let c = neighbor.render()?;
            sides.push((
                stem(&t.name)?.to_owned(),
                stem(&c.name)?.to_owned(),
                t.decisions,
                c.decisions,
            ));
        }
        // P-65.7.6.2(2) compares the second component if the ends tie.
        sides.sort_by(|a, b| compare(&a.0, &b.0).then_with(|| compare(&a.1, &b.1)));
        let [l, r] = sides.as_slice() else {
            return Ok(None);
        };
        let inner = if l.1 == r.1 {
            if l.1.contains('-') {
                return Ok(None);
            }
            format!("di{}", l.1)
        } else {
            format!("{} {}", l.1, r.1)
        };
        let mut named = generated_linear_result(
            &format!("{} {inner} {} trianhydride", l.0, r.0),
            Junction::Oxygen,
        );
        named.kind = NameKind::Systematic;
        named.decisions[0].rule_id = "en.iupac2013.p-65.7.6".into();
        named.decisions[0].source_section = "P-65.7.6.2 (2)".into();
        named.decisions[0].summary =
            "followed the three actual oxygen bridges, comparing terminal then adjacent acids"
                .into();
        for (_, _, d, c) in sides {
            named.decisions.extend(d);
            named.decisions.extend(c);
        }
        return Ok(Some(named));
    }
    let (choices, rule) = if candidates.len() == 1 {
        (plans.keys().copied().collect::<Vec<_>>(), "P-65.7.6.1")
    } else if let Some(DiacidChoice::Selected(i, rule)) = decide_diacid(&candidates)? {
        (vec![i], rule)
    } else {
        let first = plans.values().next().unwrap().graph();
        for plan in plans.values().skip(1) {
            if !first.is_isomorphic_to(plan.graph()).map_err(invalid)? {
                return Err(NamingFailure::Unresolved {
                    message: "non-equivalent diacid parents remain tied".into(),
                    rule_area: "P-44/P-45".into(),
                    causes: vec![],
                });
            }
        }
        (plans.keys().copied().collect(), "P-45.5")
    };
    // P-65.7.6.2, second example. When the original ends
    // coincide and unlike internal acids compete, the printed
    // arrangement can put the diacid last instead of in path order.
    // Preserve both spellings as structural input without a unique PIN.
    if kind == NameKind::Preferred
        && equal_ends
        && plans.len() == 2
        && choices.len() == 1
        && plans.values().all(|p| p.substituents().is_empty())
    {
        return Err(NamingFailure::Unresolved{
            message:"P-65.7.6.2 example 2 and the sequential dianhydride order disagree for equal ends and unlike internal acids".into(),
            rule_area:"P-65.7.6.1/P-65.7.6.2".into(),causes:vec![]});
    }
    let all = g
        .atoms
        .iter()
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    let mut results = Vec::new();
    for i in choices {
        let parent = &plans[&i];
        let middle = parent.render()?;
        let ports = &components[&i];
        let equivalent = same_rooted_component(
            parent.graph(),
            &ports[0].carbon,
            parent.graph(),
            &ports[1].carbon,
        )?;
        let mut arms = Vec::new();
        for site in ports {
            let mut ids = super::rooted_residue::component(g, &site.organyl, &site.oxygen, &all);
            ids.insert(site.oxygen.clone());
            let (mut arm, _) = fragment(g, &ids, &site.organyl);
            arm.atoms
                .iter_mut()
                .find(|a| a.id == site.oxygen)
                .unwrap()
                .implicit_hydrogens = 1;
            crate::engine::validate_public_graph_semantics(&arm)?;
            let name = if let Some((_, end)) = ends.iter().find(|(p, _)| p.carbon == site.organyl) {
                end.render()?
            } else {
                let Some(plan) = acid_plan(&arm, &[(&site.organyl, &site.oxygen)])? else {
                    return Ok(None);
                };
                plan.render()?
            };
            let loc = parent
                .numbering()
                .iter()
                .position(|a| a.atom == site.carbon)
                .ok_or_else(|| invalid("missing selected acid carbon"))?
                + 1;
            arms.push((
                stem(&name.name)?.to_owned(),
                loc,
                crate::chemistry::normalized_benzene_representation(&arm).map_err(invalid)?,
                name.decisions,
            ));
        }
        let same = arms[0].2.is_isomorphic_to(&arms[1].2).map_err(invalid)?;
        let order = compare(&arms[0].0, &arms[1].0);
        if same != order.is_eq() || same != (arms[0].0 == arms[1].0) {
            return Err(unsupported("acid terminal order unresolved"));
        }
        if order.is_gt() {
            arms.swap(0, 1);
        }
        let cite = |idx: usize| {
            let (word, loc, ..) = &arms[idx];
            if equivalent {
                word.clone()
            } else if word.contains('-') {
                let (a, b) = super::plan::derived_residue_marks(word);
                format!("{loc}-{a}{word}{b}")
            } else {
                format!("{loc}-{word}")
            }
        };
        let center = stem(&middle.name)?;
        let word = if kind == NameKind::Systematic {
            if equivalent {
                return Ok(None);
            }
            // P-65.7.6.2(2) compares *terminal acids*, even
            // when the substitutive method orders a modified acid
            // by the initial letters of its oxo or acyloxy prefix.
            let mut terms = Vec::new();
            let mut keys = Vec::new();
            for (idx, (_, loc, arm, _)) in arms.iter().enumerate() {
                let arm_facts = crate::chemistry::functional_occurrences(arm).map_err(invalid)?;
                let Some((port, end)) = ends
                    .iter()
                    .find(|(port, _)| arm.atoms.iter().any(|a| a.id == port.carbon))
                else {
                    return Ok(None);
                };
                let terminal_word = end.render()?;
                let first = stem(&terminal_word.name)?.to_owned();
                if super::acid_replacement::junctions(&arm_facts).is_empty() {
                    terms.push(cite(idx));
                    keys.push((first, center.to_owned()));
                    continue;
                }
                let Some((_, other)) = plans.iter().find(|(j, _)| {
                    **j != i && components[j].iter().any(|p| p.oxygen == port.oxygen)
                }) else {
                    return Ok(None);
                };
                let path = other.numbering();
                if !other.substituents().is_empty()
                    || !same_rooted_component(
                        other.graph(),
                        &path[0].atom,
                        other.graph(),
                        &path[path.len() - 1].atom,
                    )?
                {
                    return Ok(None);
                }
                let other_word = other.render()?;
                let second = stem(&other_word.name)?;
                if first.contains('-') || second.contains('-') {
                    return Ok(None);
                }
                terms.push(format!("{loc}-({first} {second})"));
                keys.push((first, second.to_owned()));
            }
            let order =
                compare(&keys[0].0, &keys[1].0).then_with(|| compare(&keys[0].1, &keys[1].1));
            if order.is_gt() {
                terms.swap(0, 1);
            }
            if order.is_eq() && terms[0] != terms[1] {
                return Err(unsupported("sequential acid direction unresolved"));
            }
            format!("{} {center} {} trianhydride", terms[0], terms[1])
        } else if same {
            if arms[0].0.contains('-') {
                let (a, b) = super::plan::derived_residue_marks(&arms[0].0);
                format!("bis{a}{}{b} {center} dianhydride", arms[0].0)
            } else {
                format!("di{} {center} dianhydride", arms[0].0)
            }
        } else {
            format!("{} {center} {} dianhydride", cite(0), cite(1))
        };
        let mut named = generated_linear_result(&word, Junction::Oxygen);
        named.kind = kind;
        if kind == NameKind::Systematic {
            named.decisions[0].rule_id = "en.iupac2013.p-65.7.6".into();
        }
        named.decisions[0]
            .source_section
            .push_str(&format!("/{rule}"));
        if candidates.len() > 1 {
            named.decisions[0].source_section.push_str("/P-65.7.6.2");
        }
        named.decisions[0].summary = format!(
            "selected the acid at {} and {} with both original oxygen ports and complete adjacent residues",
            ports[0].carbon, ports[1].carbon
        );
        named.decisions.extend(middle.decisions);
        for (_, _, _, d) in arms {
            named.decisions.extend(d);
        }
        results.push(named);
    }
    results.sort_by(|a, b| compare(&a.name, &b.name));
    if results.len() > 1
        && compare(&results[0].name, &results[1].name).is_eq()
        && results[0].name != results[1].name
    {
        return Err(unsupported("unresolved diacid citation order"));
    }
    Ok(results.into_iter().next())
}

// P-65.7.6.1-.2: parse terminal acids as complete words before
// interpreting an external attachment locant. An internal 3-bromo
// or 4-oxo locant must never be taken as the middle acid position.
fn terminal(word: &str) -> Result<Option<ArmSource>, NamingFailure> {
    use super::organic_parser::{OrganicPrincipalGroupAtoms as Group, parse_organic_name};
    let (loc, stem) = if let Some((number, rest)) = word.split_once('-')
        && let Ok(loc) = number.parse::<usize>()
    {
        if let Some((unit, "", _)) =
            super::orthography::split_source_enclosure(rest).map_err(invalid)?
        {
            (Some(loc), unit)
        } else if !rest.contains('-')
            && !rest.starts_with('(')
            && parse_organic_name(&format!("{word} acid"))?.is_none()
        {
            (Some(loc), rest)
        } else {
            (None, word)
        }
    } else {
        (None, word)
    };
    let Some(mut p) = parse_organic_name(&format!("{stem} acid"))? else {
        return Ok(None);
    };
    let (c, o) = match p.principal_group {
        Some(Group::Acid {
            carbon, hydroxy, ..
        }) => (carbon, hydroxy),
        Some(Group::Polyacid { mut sites }) if sites.len() == 1 => {
            let (c, _, o) = sites.pop().unwrap();
            (c, o)
        }
        _ => return Ok(None),
    };
    super::acid_replacement::remove_terminal(&mut p.graph, &o);
    Ok(Some((
        (p.graph, c),
        loc,
        !p.ast.general_form && !p.ast.unqualified_syntax,
    )))
}

pub(super) fn read_dianhydride(
    name: &str,
) -> Result<Option<super::acid_replacement::Source>, NamingFailure> {
    let Some(body) = name.strip_suffix(" dianhydride") else {
        return Ok(None);
    };
    if body.contains("thioic") || body.contains("sulfanyl") || body.contains("sulfonic") {
        return Ok(None);
    }
    let words = body.split(' ').collect::<Vec<_>>();
    let (left, mut center, mut right) = match words.as_slice() {
        [both, center] => {
            let t = if let Some(inner) = both.strip_prefix("di") {
                inner
            } else if let Some(rest) = both.strip_prefix("bis")
                && let Some((unit, "", _)) =
                    super::orthography::split_source_enclosure(rest).map_err(invalid)?
            {
                unit
            } else {
                return Ok(None);
            };
            (t, *center, t)
        }
        [a, b, c] => (*a, *b, *c),
        _ => return Ok(None),
    };
    // A substituted monobasic residue can precede the diacid
    // in the printed P-65.7.6.2(1) example. Count suffix sites
    // before assigning the three roles.
    if right.ends_with("dioic") && !center.ends_with("dioic") {
        std::mem::swap(&mut right, &mut center);
    }
    assemble(center, terminal(left)?, terminal(right)?, None)
}

type ArmSource = ((ChemicalGraphV1, String), Option<usize>, bool);
fn assemble(
    center: &str,
    left: Option<ArmSource>,
    right: Option<ArmSource>,
    sequence: Option<bool>,
) -> Result<Option<super::acid_replacement::Source>, NamingFailure> {
    use super::organic_parser::{
        OrganicPrincipalAst as A, OrganicPrincipalGroupAtoms as Group, parse_organic_name,
    };
    let Some(p) = parse_organic_name(&format!("{center} acid"))? else {
        return Ok(None);
    };
    let (
        A::Polyacid {
            locants,
            external: false,
        },
        Some(Group::Polyacid { sites }),
    ) = (p.ast.principal, p.principal_group)
    else {
        return Ok(None);
    };
    if sites.len() != 2 || locants.len() != 2 {
        return Ok(None);
    }
    let (Some((a, l, qa)), Some((b, r, qb))) = (left, right) else {
        return Ok(None);
    };
    let (graph, ambiguous) = allocate(&p.graph, &sites, &locants, &[a, b], &[(0, l), (1, r)])?;
    if ambiguous {
        return Err(NamingFailure::Ambiguous {
            message: "inequivalent diacid sites require terminal group locants".into(),
        });
    }
    let mut qualified = qa && qb && !p.ast.unqualified_syntax && !p.ast.general_form;
    if let Some(ordered) = sequence {
        let equivalent = same_rooted_component(&p.graph, &sites[0].0, &p.graph, &sites[1].0)?;
        qualified &= ordered && l.is_some() == r.is_some() && l.is_some() != equivalent;
    }
    Ok(Some(super::acid_replacement::Source {
        graph,
        qualified,
        general: sequence.is_some(),
    }))
}

// P-65.7.6.2(2). Open one of two equivalent acid sites and
// attach a terminal acid. Keep the other site for the next bridge.
fn extend_arm(
    end: &str,
    middle: &str,
) -> Result<Option<((ChemicalGraphV1, String), bool)>, NamingFailure> {
    use super::organic_parser::{
        OrganicPrincipalAst as A, OrganicPrincipalGroupAtoms as Group, parse_organic_name,
    };
    let Some((fragment, None, q)) = terminal(end)? else {
        return Ok(None);
    };
    let Some(p) = parse_organic_name(&format!("{middle} acid"))? else {
        return Ok(None);
    };
    let (
        A::Polyacid {
            external: false, ..
        },
        Some(Group::Polyacid { sites }),
    ) = (p.ast.principal, p.principal_group)
    else {
        return Ok(None);
    };
    let [a, b] = sites.as_slice() else {
        return Ok(None);
    };
    if !same_rooted_component(&p.graph, &a.0, &p.graph, &b.0)? {
        return Err(NamingFailure::Ambiguous {
            message: "sequential acid lacks its bridge locants".into(),
        });
    }
    let mut g =
        super::ester_owner::ester_assembly::attach_fragments(&p.graph, &[&a.2], &[fragment], &[0])?;
    super::acid_replacement::remove_terminal(&mut g, &b.2);
    Ok(Some((
        (g, b.0.clone()),
        q && !p.ast.unqualified_syntax && !p.ast.general_form,
    )))
}

pub(super) fn read_sequence(
    name: &str,
) -> Result<Option<super::acid_replacement::Source>, NamingFailure> {
    let Some(body) = name.strip_suffix(" trianhydride") else {
        return Ok(None);
    };
    if body.contains("sulfonic") {
        return Ok(None);
    }
    let words = body.split(' ').collect::<Vec<_>>();
    // P-65.7.6.2(2). Qualify the written direction from the
    // parsed terminal and adjacent acid words, not from renaming
    // the assembled graph. For a located terminal, separate the
    // middle acid's locant from the end acid's own locants.
    let (center, left, right, ordered) = match words.as_slice() {
        [a, b, c, d] if b.ends_with("dioic") && c.ends_with("dioic") => {
            let Some((arm, q)) = extend_arm(d, c)? else {
                return Ok(None);
            };
            (
                *b,
                terminal(a)?,
                Some((arm, None, q)),
                !compare(a, d).then_with(|| compare(b, c)).is_gt() && b != c,
            )
        }
        [a, b, d] if b.starts_with("di") && b.ends_with("dioic") => {
            let inner = &b[2..];
            let Some((arm, q)) = extend_arm(d, inner)? else {
                return Ok(None);
            };
            (
                inner,
                terminal(a)?,
                Some((arm, None, q)),
                !compare(a, d).is_gt(),
            )
        }
        [a, b, c, d] if b.ends_with("dioic") && c.contains("-(") && d.ends_with("dioic)") => {
            let Some((loc, end)) = c.split_once("-(") else {
                return Ok(None);
            };
            let Ok(n) = loc.parse::<usize>() else {
                return Ok(None);
            };
            let Some((arm, q)) = extend_arm(end, &d[..d.len() - 1])? else {
                return Ok(None);
            };
            {
                let Some((num, first)) = a.split_once('-') else {
                    return Ok(None);
                };
                let Some(t @ (_, Some(l), _)) = terminal(a)? else {
                    return Ok(None);
                };
                let order = compare(first, end).then_with(|| compare(b, &d[..d.len() - 1]));
                (
                    *b,
                    Some(t),
                    Some((arm, Some(n), q)),
                    order.is_lt() && l.to_string() == num && loc == n.to_string(),
                )
            }
        }
        [a, b, c, d] if a.contains("-(") && b.ends_with("dioic)") && c.ends_with("dioic") => {
            let Some((loc, end)) = a.split_once("-(") else {
                return Ok(None);
            };
            let Ok(n) = loc.parse::<usize>() else {
                return Ok(None);
            };
            let Some((arm, q)) = extend_arm(end, &b[..b.len() - 1])? else {
                return Ok(None);
            };
            {
                let Some((num, last)) = d.split_once('-') else {
                    return Ok(None);
                };
                let Some(t @ (_, Some(l), _)) = terminal(d)? else {
                    return Ok(None);
                };
                let order = compare(end, last).then_with(|| compare(&b[..b.len() - 1], c));
                (
                    *c,
                    Some((arm, Some(n), q)),
                    Some(t),
                    order.is_lt() && l.to_string() == num && loc == n.to_string(),
                )
            }
        }
        _ => return Ok(None),
    };
    assemble(center, left, right, Some(ordered))
}

pub(crate) fn name_p65_7_6_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_7_6_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if graph.atoms.iter().filter(|a| a.atomic_number == 8).count() >= 6
        && let Some(named) = super::acid_replacement::oxygen_derivative(graph, kind)?
        && named
            .decisions
            .first()
            .is_some_and(|d| d.source_section.starts_with("P-65.7.6"))
    {
        return Ok(named);
    }
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    if let Some(named) = sulfur_pair(graph, kind)? {
        return Ok(named);
    }
    Err(unsupported("graph is not a reviewed P-65.7.6 example"))
}

pub(super) fn sulfur_pair(
    graph: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<Option<NamingResult>, NamingFailure> {
    // P-65.7.6.4.1: two neutral divalent sulfur junctions have
    // the same acid order. Verify actual S ports in the original graph
    // before using an oxygen reference, never enumerate chain lengths.
    if kind == NameKind::Preferred
        && super::ester_owner::closed(graph)
        && graph.atoms.iter().filter(|a| a.atomic_number == 16).count() == 2
        && graph
            .atoms
            .iter()
            .all(|a| matches!(a.atomic_number, 6 | 8 | 16))
        && graph.atoms.iter().filter(|a| a.atomic_number == 8).count() == 4
    {
        let mut reference = graph.clone();
        for atom in reference.atoms.iter_mut().filter(|a| a.atomic_number == 16) {
            if atom.implicit_hydrogens != 0 {
                return Ok(None);
            }
            atom.atomic_number = 8;
        }
        let facts = crate::chemistry::functional_occurrences(&reference).map_err(invalid)?;
        let bridges = super::acid_replacement::junctions(&facts);
        if bridges.len() == 2
            && graph
                .atoms
                .iter()
                .filter(|a| a.atomic_number == 16)
                .all(|a| bridges.contains_key(a.id.as_str()))
            && let Some(n) = super::acid_replacement::oxygen_derivative(&reference, kind)?
            && let Some(terms) = n.name.strip_suffix(" dianhydride")
            && n.decisions
                .first()
                .is_some_and(|d| d.source_section.starts_with("P-65.7.6"))
        {
            let mut named =
                generated_linear_result(&format!("{terms} bis(thioanhydride)"), Junction::Sulfur);
            named.decisions.extend(n.decisions.into_iter().skip(1));
            return Ok(Some(named));
        }
    }
    Ok(None)
}

pub(super) fn read_sulfur_pair(
    name: &str,
) -> Result<Option<super::acid_replacement::Source>, NamingFailure> {
    if let Some(terms) = name.strip_suffix(" bis(thioanhydride)")
        && let Some(mut source) = read_dianhydride(&format!("{terms} dianhydride"))?
    {
        let facts = crate::chemistry::functional_occurrences(&source.graph).map_err(invalid)?;
        let bridges = super::acid_replacement::junctions(&facts);
        if bridges.len() != 2
            || source
                .graph
                .atoms
                .iter()
                .any(|a| !matches!(a.atomic_number, 6 | 8))
        {
            return Err(unsupported("two equivalent sulfur junctions required"));
        }
        for a in &mut source.graph.atoms {
            if bridges.contains_key(a.id.as_str()) {
                a.atomic_number = 16;
            }
        }
        crate::engine::validate_public_graph_semantics(&source.graph)?;
        return Ok(Some(source));
    }
    Ok(None)
}

pub(crate) fn parse_p65_7_6(name: &str, kind: NameKind) -> Result<P6576ParseResult, NamingFailure> {
    let source = match kind {
        NameKind::Preferred if name.ends_with(" bis(thioanhydride)") => read_sulfur_pair(name)?,
        NameKind::Preferred => read_dianhydride(name)?,
        NameKind::Systematic => read_sequence(name)?,
        _ => None,
    };
    if let Some(source) = source {
        let named = name_with_kind(&source.graph, kind)?;
        if !source.qualified || named.name != name {
            return Err(invalid("acid order or source qualification differs"));
        }
        return Ok(P6576ParseResult {
            graph: source.graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not a reviewed P-65.7.6 example"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P6576ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Junction {
    Oxygen,
    Sulfur,
}

fn generated_linear_result(name: &str, junction: Junction) -> NamingResult {
    let (section, rule_id, summary) = match junction {
        Junction::Oxygen => (
            "P-65.7.6.0/P-65.7.6.1",
            "en.iupac2013.p65.7.6.sequential-dianhydride.generated",
            "counted two oxygen anhydride junctions, oriented the linear acid-component sequence from the alphabetically earlier terminal acid, preserved structural order, and retained the preferred di prefix",
        ),
        Junction::Sulfur => (
            "P-65.7.6.0/P-65.7.6.1/P-65.7.6.4.1",
            "en.iupac2013.p65.7.6.identical-chalcogen.generated",
            "counted two identical sulfur anhydride junctions, oriented the acid-component sequence from the alphabetically earlier terminal acid, and selected the multiplicative class bis(thioanhydride)",
        ),
    };
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: rule_id.into(),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let (section, method, summary) = match source.method {
        Method::AcidSenior => (
            "P-65.7.6.1/P-41",
            "acid-senior",
            "kept the senior borinic acid parent and expressed both anhydride links as acetyloxy substituents",
        ),
        Method::SequentialDianhydride => (
            "P-65.7.6.1",
            "sequential-dianhydride",
            "read acid groups in structural order from the alphabetically lower terminal acid and retained the di multiplicative prefix required for a preferred name",
        ),
        Method::LinearSubstitutive => (
            "P-65.7.6.2",
            "linear-substitutive",
            "selected the preferred dicarboxylic acid and named the adjoining acid residue substitutively; this method supplies the preferred name",
        ),
        Method::LinearSequential => (
            "P-65.7.6.2",
            "linear-sequential",
            "read every acid group in structural order from the alphabetically lower end and applied the appropriate polyanhydride class term as a general alternative",
        ),
        Method::PolybasicResidue => (
            "P-65.7.6.3",
            "polybasic-residue",
            "ordered monobasic acid residues alphabetically before the located polybasic acid residue and selected the numerical anhydride class",
        ),
        Method::IdenticalChalcogen => (
            "P-65.7.6.4.1",
            "identical-chalcogen",
            "used a multiplicative bis(thioanhydride) class because all anhydride junction chalcogens are sulfur",
        ),
        Method::MixedChalcogen => (
            "P-65.7.6.4.2",
            "mixed-chalcogen",
            "selected the senior junction chalcogen by O > S > Se > Te and named lower-priority junctions substitutively",
        ),
        Method::CarbonylReplacement => (
            "P-65.7.6.4.3/P-65.3",
            "carbonyl-replacement",
            "distinguished carbonyl oxygen replacement from junction replacement and used thiocarboxylic-acid or thioacyl component terminology",
        ),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.7.6.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.7.6 di- and polyanhydrides".into(),
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_reviewed_name_has_a_valid_round_trip_graph() {
        for source in SOURCE_NAMES {
            let parsed = parse_p65_7_6(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert_eq!(
                name_with_kind(&parsed.graph, source.kind).unwrap().name,
                source.name
            );
        }
    }

    #[test]
    fn linear_dianhydrides_are_generated_beyond_the_source_examples() {
        for name in [
            "acetic pentanedioic hexanoic dianhydride",
            "dipropanoic hexanedioic dianhydride",
            "butanoic heptanedioic pentanoic bis(thioanhydride)",
            "dihexanoic octanedioic bis(thioanhydride)",
        ] {
            let parsed = parse_p65_7_6(name, NameKind::Preferred).unwrap();
            assert_eq!(name_p65_7_6_preferred(&parsed.graph).unwrap().name, name);
        }
    }

    #[test]
    fn terminal_acid_orientation_is_canonicalized() {
        let error = parse_p65_7_6(
            "hexanoic pentanedioic acetic dianhydride",
            NameKind::Preferred,
        )
        .unwrap_err();
        assert!(matches!(error, NamingFailure::InvalidInput { .. }));
    }
}
