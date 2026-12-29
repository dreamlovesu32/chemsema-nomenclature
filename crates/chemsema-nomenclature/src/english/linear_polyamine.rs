//! P-62.2.4.1.3: unbranched neutral alpha,omega polyamines.
//! Keep the original N positions separate from the replacement skeleton.
use super::{
    alkane, amine_parser,
    ester_owner::{closed, ester_assembly::Builder},
    general::NameDesignation as D,
    plan, preferred, rooted_residue,
};
use crate::{
    NameInput, NameKind, NameParseResult, NamingFailure as E, NamingLanguage, NamingResult,
    RuleDecision, RuleSetId, graph::*,
};
use std::collections::{BTreeMap, BTreeSet};

fn invalid(msg: impl Into<String>) -> E {
    E::InvalidInput {
        message: msg.into(),
    }
}
fn pending(msg: &str) -> E {
    E::Unresolved {
        rule_area: "P-62.2.4.1.3/P-51.3/P-51.4".into(),
        message: msg.into(),
        causes: vec![],
    }
}
pub(super) fn trace(section: &str, msg: &str) -> RuleDecision {
    RuleDecision {
        rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
        source_section: section.into(),
        summary: msg.into(),
    }
}
fn parent(n: usize) -> Result<String, E> {
    let alk = alkane::alkane_parent_name(n)
        .ok_or_else(|| pending("diamine chain outside lexical range"))?;
    Ok(format!("{alk}-1,{n}-diamine"))
}
struct Linear<'a> {
    graph: &'a ChemicalGraphV1,
    path: Vec<&'a str>,
    ns: Vec<usize>,
}
impl<'a> Linear<'a> {
    fn map(g: &'a ChemicalGraphV1) -> Result<Option<Self>, E> {
        if !g.atoms.iter().all(|a| matches!(a.atomic_number, 6 | 7))
            || g.atoms.iter().filter(|a| a.atomic_number == 7).count() < 3
            || !g.bonds.iter().all(|b| b.kind == BondKind::Single)
            || g.bonds.len() + 1 != g.atoms.len()
            || !closed(g)
        {
            return Ok(None);
        }
        let mut adj: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
        for b in &g.bonds {
            let [a, z] = &b.atoms;
            adj.entry(a).or_default().push(z);
            adj.entry(z).or_default().push(a);
        }
        let mut nitrogen = BTreeSet::new();
        let mut start = None;
        for a in &g.atoms {
            let Some(edges) = adj.get(a.id.as_str()) else {
                return Ok(None);
            };
            match (a.atomic_number, edges.len(), a.implicit_hydrogens) {
                (6, 2, 2) => continue,
                (7, 1, 2) => start = Some(a.id.as_str()),
                (7, 2, 1) => (),
                _ => return Ok(None),
            }
            nitrogen.insert(a.id.as_str());
        }
        let Some(mut tail) = start else {
            return Ok(None);
        };
        plan::check_mapped_atom_budget(g.atoms.len())?;
        let mut path = vec![];
        let mut ns = vec![];
        loop {
            if nitrogen.contains(tail) {
                if ns.last() == Some(&path.len().saturating_sub(1)) {
                    return Ok(None);
                }
                ns.push(path.len());
            }
            let next = adj[tail].iter().copied().find(|id| Some(id) != path.last());
            path.push(tail);
            let Some(id) = next else { break };
            tail = id;
        }
        Ok((path.len() == g.atoms.len()).then_some(Self { graph: g, path, ns }))
    }
    fn lengths(&self) -> Vec<usize> {
        self.ns.windows(2).map(|p| p[1] - p[0] - 1).collect()
    }
    // P-51.4.1.1-.4: keep both terminal suffix groups outside the
    // parent. Each remaining nitrogen is an isolated NH with two C bonds.
    fn replacement(&self) -> Result<String, E> {
        let mut skeleton = self.graph.clone();
        for (i, j) in [(0, 1), (self.path.len() - 1, self.path.len() - 2)] {
            super::acid_replacement::remove_terminal(&mut skeleton, self.path[i]);
            skeleton
                .atoms
                .iter_mut()
                .find(|a| a.id == self.path[j])
                .unwrap()
                .implicit_hydrogens += 1;
        }
        let n = skeleton.atoms.len();
        let hydride =
            super::parent_hydrides::name_acyclic_parent_hydride(&skeleton).map_err(invalid)?;
        Ok(format!("{}-1,{n}-diamine", hydride.name))
    }
    // P-45.1.1: cut the two actual bonds to the central linker. The
    // complete identical terminal diamines include both suffix nitrogen atoms.
    fn multiplied(&self, l: &[usize]) -> Result<Option<String>, E> {
        let (n, link) = match l {
            [n, m, r] if n == r && *n >= *m && *n >= 2 => (
                *n,
                if *m == 1 {
                    "methylene".into()
                } else {
                    let stem = alkane::alkane_parent_name(*m)
                        .ok_or_else(|| pending("bridge outside alkane grammar"))?;
                    format!("({stem}-1,{m}-diyl)")
                },
            ),
            [n, m, k, r] if n == r && m == k && *n >= *m && *n >= 2 && *m >= 2 => {
                (*n, twin_link("azanediyl", *m)?)
            }
            _ => return Ok(None),
        };
        let center = &self.path[self.ns[1] + 1..self.ns[self.ns.len() - 2]];
        combine(self.graph, center, n, link)
    }
    fn arm(&self, i: usize, left: bool) -> Result<plan::SubstituentAttachment, E> {
        let (root, slice) = if left {
            (self.path[i - 1], &self.path[..i])
        } else {
            (self.path[i + 1], &self.path[i + 1..])
        };
        let ids = slice.iter().map(|s| s.to_string()).collect();
        rooted_residue::carbon_child(self.graph, self.path[i], root, &ids, 0)?
            .ok_or_else(|| pending("incomplete aminoalkyl reference"))
    }
    // P-44.3.2/P-45.2.1-.3. Each N-to-N carbon segment can bear
    // two suffixes. Maximize length then the number of actual N arms.
    fn substitutive(&self, l: &[usize]) -> Result<String, E> {
        let choices = self.substitutive_choices(l)?;
        // P-45.5 is applied only to a preferred request, after the
        // principal-chain, substitution and locant criteria have tied.
        let selected = choices
            .iter()
            .min_by(|a, b| preferred::compare_iupac_alphanumerical_names(a, b))
            .unwrap();
        if choices.iter().any(|v| {
            v != selected && preferred::compare_iupac_alphanumerical_names(v, selected).is_eq()
        }) {
            return Err(pending("distinct substitutive parent assignments tie"));
        }
        Ok(selected.clone())
    }
    fn substitutive_choices(&self, l: &[usize]) -> Result<Vec<String>, E> {
        let rank = |i: usize| (l[i], usize::from(i > 0) + usize::from(i + 1 < l.len()));
        let best = (0..l.len()).map(rank).max().unwrap();
        if best.0 < 2 {
            return Err(pending(
                "mononuclear diamine carrier requires geminal numbering",
            ));
        }
        let mut choices = Vec::new();
        for i in (0..l.len()).filter(|&i| rank(i) == best) {
            let mut arms = Vec::new();
            if i > 0 {
                arms.push(self.arm(self.ns[i], true)?);
            }
            if i + 1 < l.len() {
                arms.push(self.arm(self.ns[i + 1], false)?);
            }
            let mut words = arms
                .iter()
                .map(plan::residue_branch_word)
                .collect::<Result<Vec<_>, _>>()?;
            words.sort_by(|a, b| preferred::compare_iupac_alphanumerical_names(a, b));
            let mut units = BTreeMap::new();
            for (k, word) in words.iter().enumerate() {
                let site = if k == 0 { 1 } else { l[i] };
                units
                    .entry((word.clone(), true, false))
                    .or_insert_with(Vec::new)
                    .push(super::fundamentals::Locant::Composite(
                        amine_parser::indexed_n_word(site, 0),
                    ));
            }
            let prefix = plan::MappedNamePlan::typed_prefix_units(units, false)?
                .into_iter()
                .map(|(_, term)| term)
                .collect::<Vec<_>>()
                .join("-");
            choices.push(format!("{}{}", plain(&prefix), parent(l[i])?));
        }
        Ok(choices)
    }
    fn select(&self) -> Result<NamingResult, E> {
        let lengths = self.lengths();
        let mut decisions = vec![trace(
            "P-62.2.4",
            "mapped each actual nitrogen and the intervening diamine carbon paths",
        )];
        let name = if self.ns.len() - 2 >= 4 {
            decisions.push(trace("P-51.4.1","excluded two terminal amino suffix groups before counting isolated nitrogen heterounits"));
            self.replacement()?
        } else if let Some(name) = self.multiplied(&lengths)? {
            decisions.push(trace(
                "P-62.2.5",
                "retained four suffix nitrogens on the two equivalent terminal diamines",
            ));
            decisions.push(trace(
                "P-45.1.1",
                "verified both rooted diamine occurrences and identical attachment positions",
            ));
            name
        } else {
            if lengths.len() >= 3
                && lengths.first() == lengths.last()
                && lengths[0] == *lengths.iter().max().unwrap()
            {
                return Err(pending(
                    "asymmetric bridge requires a separate multiplicative comparison",
                ));
            }
            decisions.push(trace("P-45.2.1","compared actual N substitutions on the longest diamine parents before assigning indexed N locants"));
            self.substitutive(&lengths)?
        };
        Ok(NamingResult {
            name,
            kind: NameKind::Preferred,
            language: NamingLanguage::English,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: vec![],
        })
    }
}
// P-45.1.1: both terminal diamines attach at N1. Verify the graph cut
// before assigning a second parent and its prime.
fn combine(
    g: &ChemicalGraphV1,
    center: &[&str],
    n: usize,
    link: String,
) -> Result<Option<String>, E> {
    let facts =
        preferred::p45_1_center_subgraph_eligibility(g, center, &["1", "1"]).map_err(invalid)?;
    if !preferred::p51_3_1_multiplicative_criteria_met(facts.into()) {
        return Ok(None);
    }
    Ok(Some(format!("N1,N1'-{link}di({})", parent(n)?)))
}
fn twin_link(core: &str, m: usize) -> Result<String, E> {
    let stem =
        alkane::alkane_parent_name(m).ok_or_else(|| pending("bridge outside alkane grammar"))?;
    Ok(format!("[{core}di({stem}-{m},1-diyl)]"))
}
fn aryl(g: &ChemicalGraphV1) -> Result<Option<NamingResult>, E> {
    if g.bonds.len() != g.atoms.len()
        || g.atoms.iter().filter(|a| a.atomic_number == 7).count() != 4
        || !g.atoms.iter().all(|a| matches!(a.atomic_number, 6 | 7))
        || !closed(g)
    {
        return Ok(None);
    }
    plan::check_mapped_atom_budget(g.atoms.len())?;
    let Some(core) = crate::chemistry::benzene_core_atoms(g).map_err(invalid)? else {
        return Ok(None);
    };
    let Some(ring) = plan::benzene_cycle(g, &core, core.first().unwrap()) else {
        return Ok(None);
    };
    let mut center: Vec<_> = ring.iter().map(String::as_str).collect();
    let mut visited = core.clone();
    let mut arms = Vec::new();
    for (pos, c) in ring.iter().enumerate() {
        let mut prev = c.as_str();
        let mut lengths = [0, 0];
        let mut part = 0;
        loop {
            let mut out =
                super::naphthalene::neighbors(g, prev).filter(|(id, _)| !visited.contains(*id));
            let Some((id, kind)) = out.next() else {
                if prev != c {
                    return Ok(None);
                }
                break;
            };
            if kind != BondKind::Single || out.next().is_some() {
                return Ok(None);
            }
            drop(out);
            visited.insert(id.to_owned());
            let a = g.atoms.iter().find(|a| a.id == id).unwrap();
            match (a.atomic_number, a.implicit_hydrogens, part) {
                (6, 2, _) => {
                    lengths[part] += 1;
                    if part == 0 {
                        center.push(id)
                    }
                }
                (7, 1, 0) => part = 1,
                (7, 2, 1) => {
                    arms.push((pos, lengths));
                    break;
                }
                _ => return Ok(None),
            }
            prev = id;
        }
    }
    let [(i, [m, n]), (j, [u, v])] = arms[..] else {
        return Ok(None);
    };
    if visited.len() != g.atoms.len() || m < 2 || n < 2 || (m, n) != (u, v) {
        return Ok(None);
    }
    let site = 1 + (j - i).min(6 - (j - i));
    let link = twin_link(&format!("1,{site}-phenylene"), m)?;
    let Some(name) = combine(g, &center, n, link)? else {
        return Ok(None);
    };
    Ok(Some(NamingResult {
        name,
        kind: NameKind::Preferred,
        language: NamingLanguage::English,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            trace(
                "P-62.2.4",
                "located both N-substituted terminal diamine parents along the phenylene arms",
            ),
            trace(
                "P-45.1.1",
                "verified identical terminal diamines on both actual bridge bonds",
            ),
        ],
        warnings: vec![],
    }))
}
fn aryl_graph(n: usize, m: usize, site: usize) -> Result<ChemicalGraphV1, E> {
    plan::check_mapped_atom_budget(6 + 2 * (n + m + 2))?;
    let mut b = Builder::default();
    let ring = b.benzene(&[1, site])?;
    for mut tip in [ring[0], ring[site - 1]] {
        for (len, h) in [(m, 1), (n, 2)] {
            for _ in 0..len {
                let c = b.add(6, 2);
                b.join(tip, c, BondKind::Single);
                tip = c;
            }
            let nitrogen = b.add(7, h);
            b.join(tip, nitrogen, BondKind::Single);
            tip = nitrogen;
        }
    }
    b.finish()
}
pub(crate) fn name(g: &ChemicalGraphV1) -> Result<Option<NamingResult>, E> {
    match Linear::map(g)? {
        Some(m) => m.select().map(Some),
        None => match super::amine_methylene::name(g)? {Some(n)=>Ok(Some(n)),None=>aryl(g)},
    }
}

// P-16.9: accept the established plain-text locants and the printed
// superscripts. A prime on a multiplied parent marks the second copy.
fn plain(word: &str) -> String {
    let mut index = false;
    word.chars()
        .map(|c| {
            let was = index;
            index = c == 'N' || was && "⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c);
            if !was && c != '′' {
                return c;
            }
            match c {
                '′' => '\'',
                '⁰' => '0',
                '¹' => '1',
                '²' => '2',
                '³' => '3',
                '⁴' => '4',
                '⁵' => '5',
                '⁶' => '6',
                '⁷' => '7',
                '⁸' => '8',
                '⁹' => '9',
                _ => c,
            }
        })
        .collect()
}
fn chain(lengths: &[usize]) -> Result<ChemicalGraphV1, E> {
    plan::check_mapped_atom_budget(lengths.iter().sum::<usize>() + lengths.len() + 1)?;
    let mut b = Builder::default();
    let mut tip = b.add(7, 2);
    for (i, n) in lengths.iter().enumerate() {
        if *n == 0 {
            return Err(invalid("zero carbon spacer"));
        }
        for _ in 0..*n {
            let c = b.add(6, 2);
            b.join(tip, c, BondKind::Single);
            tip = c;
        }
        let z = b.add(7, 1 + u8::from(i + 1 == lengths.len()));
        b.join(tip, z, BondKind::Single);
        tip = z;
    }
    b.finish()
}
fn diamine(word: &str) -> Option<usize> {
    let (alk, loc) = word.strip_suffix("-diamine")?.split_once('-')?;
    let n = alkane::parse_alkane_root(alk.strip_suffix("ane")?)?;
    (n >= 2 && loc == format!("1,{n}")).then_some(n)
}
enum Bridge {
    Chain(Vec<usize>),
    Phenylene(usize, usize, usize),
}
fn multiply(word: &str) -> Option<Bridge> {
    let (bridge, base) = word
        .strip_prefix("N1,N1'-")?
        .strip_suffix(')')?
        .rsplit_once("di(")?;
    let n = diamine(base)?;
    if bridge == "methylene" {
        return Some(Bridge::Chain(vec![n, 1, n]));
    }
    let (unit, repeated) = if let Some((core, s)) = bridge
        .strip_prefix('[')
        .and_then(|v| v.strip_suffix(")]"))
        .and_then(|v| v.split_once("di("))
    {
        (s, Some(core))
    } else {
        (bridge.strip_prefix('(')?.strip_suffix(')')?, None)
    };
    let (alk, loc) = unit.strip_suffix("-diyl")?.split_once('-')?;
    let m = alkane::parse_alkane_root(alk.strip_suffix("ane")?)?;
    if m < 2 {
        return None;
    }
    match repeated {
        None if loc == format!("1,{m}") => Some(Bridge::Chain(vec![n, m, n])),
        Some("azanediyl") if loc == format!("{m},1") => Some(Bridge::Chain(vec![n, m, m, n])),
        Some(core) if loc == format!("{m},1") => {
            let site = core
                .strip_prefix("1,")?
                .strip_suffix("-phenylene")?
                .parse::<usize>()
                .ok()?;
            (2..=4)
                .contains(&site)
                .then_some(Bridge::Phenylene(n, m, site))
        }
        _ => None,
    }
}
fn replacement(word: &str) -> Result<Option<ChemicalGraphV1>, E> {
    let Some((base, loc)) = word
        .strip_suffix("-diamine")
        .and_then(|w| w.rsplit_once('-'))
    else {
        return Ok(None);
    };
    let Some((locs, tail)) = base.split_once('-') else {
        return Ok(None);
    };
    let Some((mult, root)) = tail.split_once("aza") else {
        return Ok(None);
    };
    let Some(n) = root.strip_suffix("ane").and_then(alkane::parse_alkane_root) else {
        return Ok(None);
    };
    let Some(positions) = locs
        .split(',')
        .map(|s| s.parse::<usize>().ok())
        .collect::<Option<Vec<_>>>()
    else {
        return Ok(None);
    };
    if positions.len() < 2 || loc != format!("1,{n}") {
        return Ok(None);
    }
    if super::fundamentals::parse_basic_numerical_term(mult).ok() != Some(positions.len()) {
        return Err(invalid("aza count does not match its locants"));
    }
    let mut last = 0;
    let mut lengths = Vec::new();
    for i in positions.into_iter().chain([n + 1]) {
        if i <= last + 1 || i > n + 1 {
            return Err(invalid("aza locants overlap a suffix or another N"));
        }
        lengths.push(i - last - 1);
        last = i;
    }
    Ok(Some(chain(&lengths)?))
}
// P-62.2.4.1.3: use the ordinary N grammar and attach at its actual
// suffix atom. A side chain cannot replace an indexed suffix position.
fn substituted(word: &str) -> Result<Option<ChemicalGraphV1>, E> {
    if !word.starts_with('N') || !word.ends_with("-diamine") || !word.contains("amino") {
        return Ok(None);
    }
    let units = match amine_parser::n_units(word) {
        Ok(p) => p,
        Err(E::Unsupported { .. }) => return Ok(None),
        Err(e) => return Err(e),
    };
    let Some(n) = diamine(units.tail) else {
        return Ok(None);
    };
    if !units.carbon_prefixes.is_empty() || units.nodes.is_empty() {
        return Ok(None);
    }
    let mut g = chain(&[n])?;
    let mut occupied = BTreeSet::new();
    for node in units.nodes {
        let amine_parser::AmineNSubstituentAst::Located {
            site,
            primes: 0,
            child,
        } = node
        else {
            return Ok(None);
        };
        if !occupied.insert(site) {
            return Ok(None);
        }
        let index = if site == 1 {
            0
        } else if site == n {
            n + 1
        } else {
            return Err(invalid("N locant is not a suffix site"));
        };
        let atom = g.atoms[index].id.clone();
        super::amine_plan::append_n_children(&mut g, &atom, &[*child], 0)?;
    }
    g.validate().map_err(invalid)?;
    crate::engine::validate_public_graph_semantics(&g)?;
    Ok(Some(g))
}
fn interpret(
    word: &str,
) -> Result<Option<(ChemicalGraphV1, Option<D>, Result<NamingResult, E>)>, E> {
    if word.contains("-methylenedi") || word.ends_with("methanediamine") {
        let text=plain(word);
        if let Some(g)=super::amine_methylene::parse(&text)?{
            let (selected,alternative)=match super::amine_methylene::select(&g)?{
                Some((n,a))=>(Ok(n),a),
                None=>(name(&g)?.ok_or_else(||pending("no eligible methylene-linked amine plan")),None),
            };
            let d=if alternative.as_ref()==Some(&text){Some(D::GeneralSystematic)}else{selected.as_ref().is_ok_and(|r|r.name==text).then_some(D::Preferred)};
            return Ok(Some((g,d,selected)));
        }
    }
    if !word.ends_with("diamine") && !word.ends_with("diamine)") && !word.ends_with("ane") {
        return Ok(None);
    }
    if word == "ethylenediamine" {
        let graph = chain(&[2])?;
        let selection = super::plan::plan_organic_graph(&graph)?
            .and_then(|p| p.structure)
            .ok_or_else(|| pending("missing ethane diamine plan"))?
            .render();
        return Ok(Some((graph, Some(D::RetainedGeneral), selection)));
    }
    let text = plain(word);
    let bare = text.ends_with("ane");
    let mut is_substituted = false;
    let graph = if bare {
        if !text.contains("aza") || !text.starts_with("1,") {
            return Ok(None);
        }
        let Some(n) = text
            .rsplit_once("aza")
            .and_then(|(_, tail)| tail.strip_suffix("ane"))
            .and_then(alkane::parse_alkane_root)
        else {
            return Ok(None);
        };
        plan::check_mapped_atom_budget(n)?;
        let Ok(parsed) = super::parent_hydrides::parse_acyclic_parent_hydride(&text) else {
            return Ok(None);
        };
        parsed.graph
    } else if let Some(lengths) = multiply(&text) {
        match lengths {
            Bridge::Chain(l) => chain(&l)?,
            Bridge::Phenylene(n, m, site) => {
                let g = aryl_graph(n, m, site)?;
                let selection = aryl(&g)?.ok_or_else(|| pending("incomplete diamine bridge"))?;
                let d = (selection.name == text).then_some(D::Preferred);
                return Ok(Some((g, d, Ok(selection))));
            }
        }
    } else if let Some(g) = replacement(&text)? {
        g
    } else if let Some(g) = substituted(&text)? {
        is_substituted = true;
        g
    } else {
        return Ok(None);
    };
    let Some(mapped) = Linear::map(&graph)? else {
        return Ok(None);
    };
    let selection = mapped.select();
    let designation = if selection.as_ref().is_ok_and(|n| n.name == text) {
        Some(D::Preferred)
    } else if is_substituted {
        match mapped.substitutive_choices(&mapped.lengths()) {
            Ok(choices) if choices.contains(&text) => Some(D::GeneralSystematic),
            Err(e @ E::ResourceLimit { .. }) => return Err(e),
            _ => None,
        }
    } else {
        None
    };
    Ok(Some((graph, designation, selection)))
}
pub(crate) fn parse_public(
    input: &NameInput,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<NameParseResult>, E> {
    let Some((graph, d, selected)) = interpret(&input.name)? else {
        return Ok(None);
    };
    let mut proof = crate::name_analysis::NameEvidence::from_selection(
        &input.name,
        d,
        Some(d == Some(D::RetainedGeneral)),
        &selected,
        "P-62.2.4/P-62.2.5/P-51.4.1",
    );
    if d.is_none() {
        proof.supplied.qualification_issue = selected.as_ref().err().cloned().or_else(|| {
            Some(E::Unsupported {
                feature: "unqualified diamine parent, suffix scope, or N locants".into(),
                rule_area: "P-62.2.4/P-51.4.1".into(),
            })
        });
    }
    proof.supplied.check(input.kind)?;
    *evidence = Some(proof);
    let (canonical_name, kind, decisions, warnings) = selected.map_or_else(
        |e| {
            (
                input.name.clone(),
                NameKind::Systematic,
                vec![],
                vec![format!("{e:?}")],
            )
        },
        |n| (n.name, n.kind, n.decisions, n.warnings),
    );
    Ok(Some(NameParseResult {
        graph,
        canonical_name,
        kind,
        decisions,
        warnings,
        language: NamingLanguage::English,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
    }))
}
