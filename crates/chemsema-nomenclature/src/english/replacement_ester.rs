//! P-51.4.1 / P-65.6.3.3.4.3. Linear polyester anion skeleton.
//! Original endpoint ester oxygens are outside the heterounit count.
use super::ester_assembly::{attach_fragments, EsterComponents};
use super::*;
use crate::english::{alkane, plan, preferred as pref};
const SECTION: &str = "P-65.6.3.3.4.3/P-51.4.1";
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct Positions {
    oxa: Vec<usize>,
    oxo: Vec<usize>,
}
#[derive(Debug, Clone)]
pub struct ReplacementEsterPlan {
    graph: ChemicalGraphV1,
    chain: Vec<String>,
    ports: [String; 2],
    terminal_size: usize,
    positions: Positions,
}
fn locants(ns: &[usize]) -> String {
    ns.iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",")
}
fn multiplier(n: usize) -> Result<String, NamingFailure> {
    alkane::prefix_multiplier(n, false)
        .ok_or_else(|| failure("replacement multiplicity exceeds numerical vocabulary"))
}
impl ReplacementEsterPlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub(super) fn mapping_decision(&self) -> RuleDecision {
        trace(SECTION,&format!("fixed replacement chain {:?}, terminal alcohol oxygens {:?}, skeletal O positions {:?}, oxo positions {:?}",self.chain,self.ports,self.positions.oxa,self.positions.oxo))
    }
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        if kind == NameKind::Retained {
            return Err(failure("polyoxa ester is not a retained name"));
        }
        let n = self.chain.len();
        let terminal = format!("{}yl", plan::carbon_root(self.terminal_size)?);
        let word = if multiplied_simple_enclosure(&terminal) {
            enclose(&terminal)
        } else {
            terminal
        };
        let Positions { oxa, oxo } = &self.positions;
        let mut named = result(
            format!(
                "di{word} {}-{}oxo-{}-{}oxa{}ane-1,{n}-dioate",
                locants(oxo),
                multiplier(oxo.len())?,
                locants(oxa),
                multiplier(oxa.len())?,
                plan::carbon_root(n)?
            ),
            NameKind::Preferred,
            SECTION,
        );
        named.decisions.push(self.mapping_decision());
        Ok(named)
    }
}

pub fn plan_replacement_ester(
    g: &ChemicalGraphV1,
) -> Result<Option<ReplacementEsterPlan>, NamingFailure> {
    if g.bonds.len() + 1 != g.atoms.len()
        || g.atoms.iter().filter(|a| a.atomic_number == 8).count() < 12
        || !closed(g)
        || g.atoms.iter().any(|a| !matches!(a.atomic_number, 6 | 8))
    {
        return Ok(None);
    }
    let facts = crate::chemistry::functional_occurrences(g).map_err(|m| invalid(&m))?;
    let Some(parts) = EsterComponents::from_facts(g, &facts)? else {
        return Ok(None);
    };
    // Non-star chains with at least three diacid units and two equal
    // linear alcohol leaves. A branched or cyclic method needs separate rules.
    let ports_by_acid = parts.polyacid_ports();
    if parts.sites.len() < 6
        || !parts.independent_acid_alcohol_tree()
        || ports_by_acid.len() * 2 != parts.sites.len()
        || ports_by_acid.values().any(|v| v.len() != 2)
    {
        return Ok(None);
    }
    plan::check_mapped_atom_budget(g.atoms.len())?;
    let acids = parts
        .sites
        .iter()
        .map(|s| s.acid_component)
        .collect::<BTreeSet<_>>();
    if parts
        .sites
        .iter()
        .any(|s| acids.contains(&s.alcohol_component))
    {
        return Ok(None);
    }
    let carbonyl = parts
        .sites
        .iter()
        .map(|s| s.oxo.as_str())
        .collect::<BTreeSet<_>>();
    let mut ends = Vec::new();
    for a in &g.atoms {
        if carbonyl.contains(a.id.as_str()) {
            continue;
        }
        let mut degree = 0;
        for (n, k) in adjacent(g, &a.id) {
            if carbonyl.contains(n.id.as_str()) {
                continue;
            }
            if k != BondKind::Single {
                return Ok(None);
            }
            degree += 1;
        }
        match degree {
            1 if a.atomic_number == 6 && a.implicit_hydrogens == 3 => ends.push(a),
            2 => {}
            _ => return Ok(None),
        }
    }
    if ends.len() != 2 {
        return Ok(None);
    }
    let mut path = vec![ends[0]];
    while let Some((next, _)) = adjacent(g, &path.last().unwrap().id)
        .into_iter()
        .find(|(a, _)| {
            !carbonyl.contains(a.id.as_str()) && path.iter().rev().take(2).all(|x| x.id != a.id)
        })
    {
        if path.len() >= g.atoms.len() {
            return Ok(None);
        }
        path.push(next);
    }
    if path.len() + carbonyl.len() != g.atoms.len() {
        return Ok(None);
    }
    let k = path.iter().take_while(|a| a.atomic_number == 6).count();
    if k == 0
        || path
            .iter()
            .rev()
            .take_while(|a| a.atomic_number == 6)
            .count()
            != k
        || path.len() <= 2 * (k + 1) + 1
    {
        return Ok(None);
    }
    let mut ports = [path[k].id.clone(), path[path.len() - k - 1].id.clone()];
    let mut chain = path[k + 1..path.len() - k - 1].to_vec();
    for (port, end) in ports.iter().zip([chain[0], *chain.last().unwrap()]) {
        if !parts
            .sites
            .iter()
            .any(|s| s.oxygen == *port && s.carbon == end.id)
        {
            return Ok(None);
        }
    }
    let elements = chain.iter().map(|a| a.atomic_number).collect::<Vec<_>>();
    let Some(heterounits) = pref::p51_4_1_heterounit_count_for_chain(&elements) else {
        return Ok(None);
    };
    if !pref::p51_4_1_acyclic_skeletal_replacement_criteria_met(
        pref::P5141AcyclicSkeletalReplacementProfile {
            heterounits,
            unbranched_chain: true,
            contains_carbon: true,
            heteroatoms_part_of_principal_group: false,
            suffix_group_count_preserved: true,
            terminal_atomic_numbers: [elements[0], *elements.last().unwrap()],
        },
    ) {
        return Ok(None);
    }
    // P-51.4.1.2: parent numbering is fixed by replacement atoms
    // before added prefix locants. Equal complete keys imply reflection
    // symmetry here: the two terminal alkyl paths are identical.
    let key = |path: &[&AtomV1]| {
        let mut positions = Positions {
            oxa: vec![],
            oxo: vec![],
        };
        for (i, a) in path.iter().enumerate() {
            if a.atomic_number == 8 {
                positions.oxa.push(i + 1);
            } else if i > 0 && i + 1 < path.len() && parts.sites.iter().any(|s| s.carbon == a.id) {
                positions.oxo.push(i + 1);
            }
        }
        positions
    };
    let mut positions = key(&chain);
    chain.reverse();
    let reverse = key(&chain);
    if reverse < positions {
        positions = reverse;
        ports.reverse();
    } else {
        chain.reverse();
    }
    Ok(Some(ReplacementEsterPlan {
        graph: g.clone(),
        chain: chain.iter().map(|a| a.id.clone()).collect(),
        positions,
        ports,
        terminal_size: k,
    }))
}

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
        let Some(head) = head.strip_prefix("di") else {
            return Ok(None);
        };
        let Some(body) = body.strip_suffix("-dioate") else {
            return Ok(None);
        };
        let (head, enclosed) =
            if let Some(word) = head.strip_prefix('(').and_then(|s| s.strip_suffix(')')) {
                (word, true)
            } else {
                (head, false)
            };
        let Some(terminal) = head.strip_suffix("yl").and_then(alkane::parse_alkane_root) else {
            return Ok(None);
        };
        let qualified = enclosed == multiplied_simple_enclosure(head);
        Self::numbered(body, terminal, qualified, false)
    }
    fn numbered(
        body: &str,
        terminal: usize,
        mut qualified: bool,
        residue: bool,
    ) -> Result<Option<Self>, NamingFailure> {
        let tokens = body.split('-').collect::<Vec<_>>();
        let (oxo, m, oxa, stem, ends) = match tokens.as_slice() {
            [x, m, a, s, e] if !residue => (*x, *m, *a, *s, Some(*e)),
            [x, m, a, s] if residue => (*x, *m, *a, *s, None),
            _ => return Ok(None),
        };
        let Some(oxom) = m.strip_suffix("oxo") else {
            return Ok(None);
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
        let oxo = read_positions(oxo, n, &mut qualified)?;
        if multiplier(oxa.len())? != oxam || multiplier(oxo.len())? != oxom {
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
pub(super) fn analyze_source(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    if !name.contains("oxa") && !name.contains("bis(") {
        return Ok(None);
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
        && source.terminal == plan.terminal_size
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
        if let Some(segment) = arm.strip_prefix("carbonyloxy") {
            let Some((n, q)) = linear_diyl(centre, true)? else {
                return Ok(None);
            };
            let Some((k, d)) = linear_diyl(segment, false)? else {
                return Ok(None);
            };
            qualified &= q && d;
            chain.resize(n, Carbon);
            side.extend([Carbonyl, Oxygen]);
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
    if !body.contains("oxa") || !body.contains("oxo") {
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
fn general_chain(name: &str) -> Result<Option<ChainSource>, NamingFailure> {
    let words = name.split(' ').collect::<Vec<_>>();
    let [head, middle, acid] = words.as_slice() else {
        return Ok(None);
    };
    let Some(root) = acid
        .strip_prefix("di")
        .and_then(|s| s.strip_suffix("anedioate"))
    else {
        return Ok(None);
    };
    let Some(n) = alkane::parse_alkane_root(root) else {
        return Ok(None);
    };
    if n < 3 {
        return Ok(None);
    }
    let Some(terminal) = head
        .strip_prefix("di")
        .and_then(|s| s.strip_suffix("yl"))
        .and_then(alkane::parse_alkane_root)
    else {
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
    let qualified = qualified
        && !multiplied_simple_enclosure(&head[2..])
        && !multiplied_simple_enclosure(&acid[2..]);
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
    let Some(child) = super::carboxylic_polyester::written_ester_organyl(carbon)? else {
        return Ok(None);
    };
    let Some(acid) = super::polyester_network::written_acid(acid)? else {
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
