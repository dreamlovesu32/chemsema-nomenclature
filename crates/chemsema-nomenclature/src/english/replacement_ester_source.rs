//! Source grammar and independent attachment allocation for P-65.6.3.3.4.3.
use super::*;
// The lexical and connectivity checks do not ask the renderer for a name.
struct ChainSource {
    n: usize,
    positions: Positions,
    terminal: usize,
    qualified: bool,
}
fn read_positions(text: &str, n: usize, qualified: &mut bool) -> Result<Vec<usize>, NamingFailure> {
    let mut values = Vec::new();
    let mut seen = BTreeSet::new();
    for word in text.split(',') {
        let i = word
            .parse::<usize>()
            .map_err(|_| invalid("invalid replacement locant"))?;
        if i == 0 || i > n || !seen.insert(i) {
            return Err(invalid("duplicate or out-of-chain position"));
        }
        *qualified &=
            ordinary_locant_spelling(word, i) && values.last().is_none_or(|last| *last < i);
        values.push(i);
    }
    values.sort_unstable();
    Ok(values)
}
impl ChainSource {
    fn parse(name: &str) -> Result<Option<Self>, NamingFailure> {
        let Some((head, body)) = name.split_once(' ') else {
            return Ok(None);
        };
        let Some((head, qualified)) = doubled_word(head) else {
            return Ok(None);
        };
        let Some(body) = body.strip_suffix("-dioate") else {
            return Ok(None);
        };
        let Some(terminal) = head.strip_suffix("yl").and_then(alkane::parse_alkane_root) else {
            return Ok(None);
        };
        Self::numbered(body, terminal, qualified, false)
    }
    fn numbered(
        body: &str,
        terminal: usize,
        mut qualified: bool,
        residue: bool,
    ) -> Result<Option<Self>, NamingFailure> {
        let tokens = body.split('-').collect::<Vec<_>>();
        let (carbonyls, oxa, stem, ends) = match tokens.as_slice() {
            [x, m, a, s, e] if !residue => (Some((*x, *m)), *a, *s, Some(*e)),
            [a, s, e] if !residue => (None, *a, *s, Some(*e)),
            [x, m, a, s] if residue => (Some((*x, *m)), *a, *s, None),
            _ => return Ok(None),
        };
        let Some((oxam, root)) = stem
            .strip_suffix(if residue { "an" } else { "ane" })
            .and_then(|s| s.split_once("oxa"))
        else {
            return Ok(None);
        };
        let n = match root {
            // Historical eicos spellings are interpretable but not V3 PIN.
            "eicos" => {
                qualified = false;
                20
            }
            "heneicos" => {
                qualified = false;
                21
            }
            _ => {
                let Some(n) = alkane::parse_alkane_root(root) else {
                    return Ok(None);
                };
                n
            }
        };
        plan::check_mapped_atom_budget(n + 2 * terminal + 4)?;
        if let Some(ends) = ends {
            let ends = read_positions(ends, n, &mut qualified)?;
            if ends != [1, n] {
                return Err(invalid("terminal dioate locants must identify both ends"));
            }
        }
        let oxa = read_positions(oxa, n, &mut qualified)?;
        let oxo = if let Some((labels, word)) = carbonyls {
            let Some(term) = word.strip_suffix("oxo") else {
                return Ok(None);
            };
            let positions = read_positions(labels, n, &mut qualified)?;
            if multiplier(positions.len())? != term {
                return Err(invalid("oxo multiplier disagrees with locants"));
            }
            positions
        } else {
            Vec::new()
        };
        if multiplier(oxa.len())? != oxam {
            return Err(invalid("oxa or oxo multiplier disagrees with locants"));
        }
        if oxa.iter().chain(&oxo).any(|&i| i == 1 || i == n) || oxa.iter().any(|i| oxo.contains(i))
        {
            return Err(invalid(
                "overlapping replacement, carbonyl or suffix locations",
            ));
        }
        plan::check_mapped_atom_budget(n + 2 * terminal + 4 + oxo.len())?;
        Ok(Some(Self {
            n,
            terminal,
            positions: Positions { oxa, oxo },
            qualified,
        }))
    }
    fn skeleton(
        &self,
        root: Option<usize>,
    ) -> Result<(ChemicalGraphV1, Vec<String>), NamingFailure> {
        let mut atoms = Vec::new();
        let mut bonds = Vec::new();
        let mut bond = |a: usize, b: usize, kind: BondKind| {
            bonds.push(BondV1 {
                id: format!("chain-{a}-{b}"),
                atoms: [format!("owner{a}"), format!("owner{b}")],
                kind,
                dative_direction: None,
            })
        };
        for i in 1..=self.n {
            let oxa = self.positions.oxa.contains(&i);
            let oxo = self.positions.oxo.contains(&i) || root.is_none() && (i == 1 || i == self.n);
            atoms.push(atom(
                i,
                if oxa { 8 } else { 6 },
                if oxa || oxo {
                    0
                } else if root.is_some() && root != Some(i) && (i == 1 || i == self.n) {
                    3
                } else {
                    2
                },
            ));
            if i > 1 {
                bond(i - 1, i, BondKind::Single);
            }
        }
        for i in self
            .positions
            .oxo
            .iter()
            .copied()
            .chain([1, self.n].into_iter().filter(|_| root.is_none()))
        {
            let id = atoms.len() + 1;
            atoms.push(atom(id, 8, 0));
            bond(i, id, BondKind::Double);
        }
        let mut ports = Vec::new();
        for i in [1, self.n].into_iter().filter(|_| root.is_none()) {
            let id = atoms.len() + 1;
            atoms.push(atom(id, 8, 1));
            bond(i, id, BondKind::Single);
            ports.push(format!("owner{id}"));
        }
        let components = vec![ComponentV1 {
            id: "dioate".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }];
        let reference = ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            atoms,
            bonds,
            components,
            stereo: vec![],
            assumptions: vec![],
        };
        Ok((reference, ports))
    }
    fn graph(&self) -> Result<ChemicalGraphV1, NamingFailure> {
        let (reference, ports) = self.skeleton(None)?;
        let child = crate::english::organic_parser::carbon_residue_graph_at(
            self.terminal,
            1,
            FreeValenceOrderV1::Single,
            &[],
            &[],
        )?;
        attach_fragments(&reference, &[&ports[0], &ports[1]], &[child], &[0, 0])
    }
}
pub(crate) fn analyze_source(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    if !name.contains("oxa") && !name.contains("bis(") {
        return Ok(None);
    }
    if let Some(s) = separate_ends(name)? {
        return Ok(Some(s));
    }
    if let Some(s) = mixed_source(name)? {
        return Ok(Some(s));
    }
    let (source, general) = if let Some(source) = ChainSource::parse(name)? {
        (source, false)
    } else if let Some(source) = general_chain(name)? {
        (source, true)
    } else {
        return Ok(None);
    };
    let graph = source.graph()?;
    let Some(plan) = plan_replacement_ester(&graph)? else {
        return Err(failure(
            "polyoxa dioate requires a different component or heterounit method",
        ));
    };
    let qualified = source.qualified
        && (general || source.positions == plan.positions)
        && [source.terminal; 2] == plan.terminal_sizes
        && plan.chain.len() == source.n;
    let selected = plan.render(NameKind::Preferred);
    Ok(Some(OwnerSource {
        family: EsterOwnerFamily::Replacement,
        graph,
        construction: Some(EsterOwnerConstruction::Replacement(plan)),
        designation: qualified.then_some(if general {
            D::GeneralSystematic
        } else {
            D::Preferred
        }),
        selected,
        section: SECTION,
    }))
}

// P-65.6.3.3.4.3. Interpret a multiplied two-ended acid
// construction as a sequence of physical skeletal atoms. C=O atoms
// are explicit, and reversal reverses the whole arm, not its locants.
#[derive(Copy, Clone, PartialEq, Eq)]
enum Unit {
    Carbon,
    Oxygen,
    Carbonyl,
}
use Unit::*;
fn linear_diyl(word: &str, outer_first: bool) -> Result<Option<(usize, bool)>, NamingFailure> {
    if word == "methylene" {
        return Ok(Some((1, true)));
    }
    let Some((root, labels)) = word
        .strip_suffix("-diyl")
        .and_then(|s| s.split_once("ane-"))
    else {
        return Ok(None);
    };
    let Some(n) = alkane::parse_alkane_root(root) else {
        return Ok(None);
    };
    if n < 2 {
        return Ok(None);
    }
    let forward = labels == format!("1,{n}");
    if !forward && labels != format!("{n},1") {
        return Err(failure("nonterminal diyl needs branched allocation"));
    }
    Ok(Some((n, forward == outer_first)))
}
fn central_units(word: &str) -> Result<Option<(Vec<Unit>, bool)>, NamingFailure> {
    // P-15.3.1.2.2.4: the multiplied free valence has locant 1.
    if let Some((centre, arm)) = word.strip_suffix(')').and_then(|s| s.split_once("bis(")) {
        let mut chain = Vec::new();
        let mut side = Vec::new();
        let mut qualified = true;
        if let Some(segment) = arm.strip_prefix("carbonyloxy").or_else(|| {
            arm.strip_prefix("oxy")
                .filter(|_| !centre.ends_with("anedioyl"))
        }) {
            let Some((n, q)) = linear_diyl(centre, true)? else {
                return Ok(None);
            };
            let Some((k, d)) = linear_diyl(segment, false)? else {
                return Ok(None);
            };
            qualified &= q && d;
            chain.resize(n, Carbon);
            if arm.starts_with("carbonyloxy") {
                side.push(Carbonyl);
            }
            side.push(Oxygen);
            side.extend(std::iter::repeat_n(Carbon, k));
        } else if let Some(root) = centre.strip_suffix("anedioyl") {
            let Some(n) = alkane::parse_alkane_root(root) else {
                return Ok(None);
            };
            if n < 3 {
                return Ok(None);
            }
            let Some((inner, outer)) = arm.strip_prefix("oxy").and_then(|s| s.split_once("oxy"))
            else {
                return Ok(None);
            };
            let Some((k, d)) = linear_diyl(inner, false)? else {
                return Ok(None);
            };
            let Some((j, f)) = linear_diyl(outer, false)? else {
                return Ok(None);
            };
            qualified &= d && f;
            chain.resize(n, Carbon);
            chain[0] = Carbonyl;
            chain[n - 1] = Carbonyl;
            side.push(Oxygen);
            side.extend(std::iter::repeat_n(Carbon, k));
            side.push(Oxygen);
            side.extend(std::iter::repeat_n(Carbon, j));
        } else {
            return Ok(None);
        }
        return Ok(Some((
            side.iter()
                .rev()
                .copied()
                .chain(chain)
                .chain(side.iter().copied())
                .collect(),
            qualified,
        )));
    }
    // A second method uses an explicitly numbered replacement diyl.
    let Some(body) = word.strip_suffix("-diyl") else {
        return Ok(None);
    };
    if !body.contains("oxa") {
        return Ok(None);
    }
    let Some(s) = ChainSource::numbered(body, 0, true, false)? else {
        return Ok(None);
    };
    let mut chain = vec![Carbon; s.n];
    for i in &s.positions.oxa {
        chain[i - 1] = Oxygen;
    }
    for i in &s.positions.oxo {
        chain[i - 1] = Carbonyl;
    }
    let hetero = chain
        .iter()
        .map(|a| if *a == Oxygen { 8 } else { 6 })
        .collect::<Vec<_>>();
    if pref::p51_4_1_heterounit_count_for_chain(&hetero).is_none_or(|n| n < 4) {
        return Err(failure("central diyl lacks four skeletal heterounits"));
    }
    let reversed = |pos: &[usize]| pos.iter().rev().map(|i| s.n + 1 - i).collect::<Vec<_>>();
    let other = Positions {
        oxa: reversed(&s.positions.oxa),
        oxo: reversed(&s.positions.oxo),
    };
    Ok(Some((chain, s.qualified && s.positions <= other)))
}
fn doubled_word(text: &str) -> Option<(&str, bool)> {
    let rest = text.strip_prefix("di")?;
    let enclosed = rest.strip_prefix('(').and_then(|s| s.strip_suffix(')'));
    let word = enclosed.unwrap_or(rest);
    Some((
        word,
        enclosed.is_some() == multiplied_simple_enclosure(word),
    ))
}
fn general_chain(name: &str) -> Result<Option<ChainSource>, NamingFailure> {
    let words = name.split(' ').collect::<Vec<_>>();
    let [head, middle, acid] = words.as_slice() else {
        return Ok(None);
    };
    let Some((acid, aq)) = doubled_word(acid) else {
        return Ok(None);
    };
    let Some((head, hq)) = doubled_word(head) else {
        return Ok(None);
    };
    let Some(n) = acid
        .strip_suffix("anedioate")
        .and_then(alkane::parse_alkane_root)
    else {
        return Ok(None);
    };
    if n < 3 {
        return Ok(None);
    }
    let Some(terminal) = head.strip_suffix("yl").and_then(alkane::parse_alkane_root) else {
        return Ok(None);
    };
    let Some((centre, qualified)) = central_units(middle)? else {
        return Ok(None);
    };
    let total = 2 * (n + 1) + centre.len();
    plan::check_mapped_atom_budget(total + 2 * terminal + 4)?;
    let mut chain = vec![Carbon; total];
    for start in [n - 1, total - n] {
        chain[start] = Carbonyl;
    }
    chain[n] = Oxygen;
    chain[total - n - 1] = Oxygen;
    chain[n + 1..total - n - 1].copy_from_slice(&centre);
    let indices = |unit| {
        chain
            .iter()
            .enumerate()
            .filter_map(|(i, a)| (*a == unit).then_some(i + 1))
            .collect::<Vec<_>>()
    };
    let positions = Positions {
        oxa: indices(Oxygen),
        oxo: indices(Carbonyl),
    };
    plan::check_mapped_atom_budget(total + 2 * terminal + 4 + positions.oxo.len())?;
    let qualified = qualified && aq && hq;
    Ok(Some(ChainSource {
        n: total,
        terminal,
        positions,
        qualified,
    }))
}

// P65.6.3.3.4.3: two distinct alcohol fragments of an unsubstituted
// diacid, one of them a numbered replacement chain with a free valence.
fn mixed_source(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    let words = name.split(' ').collect::<Vec<_>>();
    let [first, second, acid] = words.as_slice() else {
        return Ok(None);
    };
    let (carbon, hetero) = if second.contains("oxa") && second.ends_with("-yl") {
        (*first, *second)
    } else if first.contains("oxa") && first.ends_with("-yl") {
        (*second, *first)
    } else {
        return Ok(None);
    };
    let Some((body, free)) = hetero.strip_suffix("-yl").and_then(|s| s.rsplit_once('-')) else {
        return Ok(None);
    };
    let Some(s) = ChainSource::numbered(body, 0, true, true)? else {
        return Ok(None);
    };
    let mut syntax = s.qualified;
    let labels = read_positions(free, s.n, &mut syntax)?;
    if labels.len() != 1 || !(labels[0] == 1 || labels[0] == s.n) {
        return Err(failure(
            "nonterminal replacement residue requires explicit branched method",
        ));
    }
    let Some(child) = super::super::carboxylic_polyester::written_ester_organyl(carbon)? else {
        return Ok(None);
    };
    let Some(acid) = super::super::polyester_network::written_acid(acid)? else {
        return Ok(None);
    };
    if acid.substituted {
        return Ok(None);
    }
    let [left, right] = acid.sites.as_slice() else {
        return Ok(None);
    };
    let left_carbon = left.0.clone();
    let right_carbon = right.0.clone();
    if !acid
        .graph
        .is_isomorphic_to_with_atom_colors(
            &acid.graph,
            &[(left_carbon, 1)].into_iter().collect(),
            &[(right_carbon, 1)].into_iter().collect(),
        )
        .map_err(|m| invalid(&m))?
    {
        return Err(NamingFailure::Ambiguous {
            message: "distinct alcoholic components require equivalent or specified diacid ports"
                .into(),
        });
    }
    let (residue, _) = s.skeleton(Some(labels[0]))?;
    let numbers = residue
        .atoms
        .iter()
        .take(s.n)
        .map(|a| a.atomic_number)
        .collect::<Vec<_>>();
    if pref::p51_4_1_heterounit_count_for_chain(&numbers).is_none_or(|n| n < 4) {
        return Err(failure(
            "replacement residue lacks four skeletal heterounits",
        ));
    }
    let carbon_fragment = crate::english::organic_parser::carbon_child_ast_graph(&child.unit)?;
    let graph = attach_fragments(
        &acid.graph,
        &[&left.2, &right.2],
        &[carbon_fragment, (residue, format!("owner{}", labels[0]))],
        &[0, 1],
    )?;
    let Some(plan) = plan_replacement_ester(&graph)? else {
        return Err(failure(
            "mixed replacement ester has a pending complete method",
        ));
    };
    let reverse = s
        .positions
        .oxa
        .iter()
        .rev()
        .map(|i| s.n + 1 - i)
        .collect::<Vec<_>>();
    syntax &= (s.positions.oxa, labels[0]) <= (reverse, s.n + 1 - labels[0])
        && acid.qualified
        && child.syntax_qualified
        && pref::compare_iupac_alphanumerical_names(first, second).is_lt();
    let selected = plan.render(NameKind::Preferred);
    Ok(Some(OwnerSource {
        family: EsterOwnerFamily::Replacement,
        graph,
        construction: Some(EsterOwnerConstruction::Replacement(plan)),
        designation: syntax.then_some(D::GeneralSystematic),
        selected,
        section: SECTION,
    }))
}

// P65.6.3.3.2.1: bind explicitly located alkyl groups to the
// written (not renumbered) chain. Omitted positions require symmetry.
fn separate_ends(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    let words = name.split(' ').collect::<Vec<_>>();
    let [first, second, body] = words.as_slice() else {
        return Ok(None);
    };
    let Some(body) = body.strip_suffix("-dioate") else {
        return Ok(None);
    };
    let Some(source) = ChainSource::numbered(body, 0, true, false)? else {
        return Ok(None);
    };
    let mut sizes = Vec::new();
    let mut labels = Vec::new();
    let mut syntax = source.qualified;
    let mut citation = Vec::new();
    for w in [*first, *second] {
        let (label, word) = match w.split_once('-') {
            Some((digits, word)) => {
                let n = digits
                    .parse::<usize>()
                    .map_err(|_| invalid("expected terminal ester position"))?;
                if n != 1 && n != source.n {
                    return Err(invalid(
                        "organyl does not refer to a terminal suffix carbon",
                    ));
                }
                syntax &= ordinary_locant_spelling(digits, n);
                (Some(n), word)
            }
            None => (None, w),
        };
        let Some(size) = word.strip_suffix("yl").and_then(alkane::parse_alkane_root) else {
            return Ok(None);
        };
        sizes.push(size);
        labels.push(label);
        citation.push(word);
    }
    plan::check_mapped_atom_budget(
        source.n + source.positions.oxo.len() + 4 + sizes.iter().sum::<usize>(),
    )?;
    if labels[0].is_some() && labels[0] == labels[1] {
        return Err(invalid("two organyls on one ester oxygen"));
    }
    let (reference, ports) = source.skeleton(None)?;
    // Preserve the carbonyl C, oxo and ester oxygen mapping even
    // when the allocation solver only needs the attachment oxygen.
    let sites = [1, source.n]
        .into_iter()
        .zip(&ports)
        .map(|(i, id)| {
            let c = format!("owner{i}");
            let oxo = adjacent(&reference, &c)
                .into_iter()
                .find(|(_, k)| *k == BondKind::Double)
                .ok_or_else(|| invalid("missing terminal carbonyl"))?
                .0
                .id
                .clone();
            Ok((c, oxo, id.clone()))
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    let children = sizes
        .iter()
        .map(|n| {
            crate::english::organic_parser::carbon_residue_graph_at(
                *n,
                1,
                FreeValenceOrderV1::Single,
                &[],
                &[],
            )
        })
        .collect::<Result<Vec<_>, _>>()?;
    let (graph, ambiguous) = super::super::ester_assembly::allocate(
        &reference,
        &sites,
        &[1, source.n],
        &children,
        &[(0, labels[0]), (1, labels[1])],
    )?;
    if ambiguous {
        return Err(NamingFailure::Ambiguous {
            message: "distinct organyls on inequivalent replacement chain ends require locants"
                .into(),
        });
    }
    let Some(plan) = plan_replacement_ester(&graph)? else {
        return Err(failure(
            "different terminal alcohols need additional replacement selection",
        ));
    };
    syntax &= sizes[0] != sizes[1]
        && pref::compare_iupac_alphanumerical_names(citation[0], citation[1]).is_lt()
        && source.positions == plan.positions
        && labels.iter().all(|l| l.is_some() == plan.locants_required);
    let selected = plan.render(NameKind::Preferred);
    Ok(Some(OwnerSource {
        family: EsterOwnerFamily::Replacement,
        graph,
        construction: Some(EsterOwnerConstruction::Replacement(plan)),
        designation: syntax.then_some(D::Preferred),
        selected,
        section: SECTION,
    }))
}
