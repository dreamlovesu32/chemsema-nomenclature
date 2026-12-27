//! P-22.2.1 / P-29.3.4.1 / P-44.1.2.1. A pyridyl parent
//! and a separately numbered phenyl child joined by a single bond.
use super::ester_assembly::{attach_fragments, EsterComponents};
use super::*;
use crate::english::{heteromonocycles, plan, rooted_residue};
const SECTION: &str = "P-65.6.3.3.4.2/P-44.1.2.1/P-29.3.4.1";

#[derive(Debug, Clone)]
pub struct HeteroarylEsterPlan {
    graph: ChemicalGraphV1,
    ring: Vec<String>,
    bridge: usize,
    position: usize,
    child: SubstituentAttachment,
    acid: AcylSubstituentPlan,
}
impl HeteroarylEsterPlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub(crate) fn mapping_decision(&self) -> RuleDecision {
        trace(
            SECTION,
            &format!(
                "N-first ring {:?}, ester carrier {}, rooted child {} at {}",
                self.ring,
                self.ring[self.position - 1],
                self.child.attachment_atom,
                self.bridge
            ),
        )
    }
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        if kind == NameKind::Retained {
            return Err(failure(
                "a substituted heteroaryl ester is not a retained parent",
            ));
        }
        if let Some(e) = plan::substituent_preferred_issue(&self.child)
            .or_else(|| self.acid.preferred_issue().cloned())
        {
            return Err(e);
        }
        let word = plan::residue_branch_word(&self.child)?;
        let (a, b) = plan::derived_residue_marks(&word);
        let acid = anion(&self.acid)?;
        let mut n = result(
            format!(
                "{}-{a}{word}{b}pyridin-{}-yl {}",
                self.bridge, self.position, acid.word
            ),
            NameKind::Preferred,
            SECTION,
        );
        n.decisions.push(self.mapping_decision());
        Ok(n)
    }
}

// P22.2.1. Cutting the other ring and capping its two substituent
// edges must give the actual retained hydride, including H and bond orders.
fn pyridine() -> Result<ChemicalGraphV1, NamingFailure> {
    heteromonocycles::parse_retained_heteromonocycle_pin("pyridine").map_err(|m| invalid(&m))
}
fn n_first(g: &ChemicalGraphV1) -> Option<Vec<String>> {
    let mut path = vec![g.atoms.iter().find(|a| a.atomic_number == 7)?.id.clone()];
    while path.len() < 6 {
        let a = adjacent(g, path.last()?)
            .into_iter()
            .find(|(a, _)| !path.contains(&a.id))?
            .0;
        path.push(a.id.clone());
    }
    Some(path)
}
fn position(path: &[String], id: &str) -> usize {
    path.iter().position(|n| n == id).unwrap() + 1
}

pub fn plan_heteroaryl_ester(
    g: &ChemicalGraphV1,
) -> Result<Option<HeteroarylEsterPlan>, NamingFailure> {
    if g.bonds.len() != g.atoms.len() + 1
        || g.atoms.iter().filter(|a| a.atomic_number == 7).count() != 1
        || !closed(g)
    {
        return Ok(None);
    }
    let facts = crate::chemistry::functional_occurrences(g).map_err(|m| invalid(&m))?;
    if plan::principal_functional_class(g, &facts) != Some("esters") {
        return Ok(None);
    }
    let Some(parts) = EsterComponents::from_facts(g, &facts)? else {
        return Ok(None);
    };
    let [a, b] = parts.sites.as_slice() else {
        return Ok(None);
    };
    if a.alcohol_component != b.alcohol_component || !parts.independent_acid_alcohol_tree() {
        return Ok(None);
    }
    plan::check_mapped_atom_budget(g.atoms.len())?;
    let ids = &parts.components[a.alcohol_component];
    let carbons = g
        .atoms
        .iter()
        .filter(|x| ids.contains(&x.id) && x.atomic_number == 6)
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    if ids.len() != 14
        || carbons.len() != 11
        || !g
            .atoms
            .iter()
            .any(|x| ids.contains(&x.id) && x.atomic_number == 7)
    {
        return Ok(None);
    }
    // Only saturated, unsubstituted acyclic monoacids in this comparison.
    for s in [a, b] {
        let acid = &parts.components[s.acid_component];
        if g.atoms
            .iter()
            .filter(|x| acid.contains(&x.id) && x.id != s.oxo)
            .any(|x| {
                x.atomic_number != 6
                    || adjacent(g, &x.id)
                        .iter()
                        .any(|(n, k)| n.id != s.oxo && *k != BondKind::Single)
            })
        {
            return Ok(None);
        }
    }
    let Some(phenyl) =
        crate::chemistry::simple_carbon_cycle(g, &carbons).map_err(|m| invalid(&m))?
    else {
        return Ok(None);
    };
    if phenyl.len() != 6 {
        return Ok(None);
    }
    let (senior, other) = match (phenyl.contains(&a.organyl), phenyl.contains(&b.organyl)) {
        (true, false) => (b, a),
        (false, true) => (a, b),
        _ => return Ok(None),
    };
    let ring = ids
        .iter()
        .filter(|id| !phenyl.contains(id) && **id != a.oxygen && **id != b.oxygen)
        .cloned()
        .collect::<BTreeSet<_>>();
    if !ring.contains(&senior.organyl) {
        return Ok(None);
    }
    let mut bridges = Vec::new();
    for id in &ring {
        for (n, k) in adjacent(g, id) {
            if phenyl.contains(&n.id) {
                bridges.push((id, &n.id, k));
            }
        }
    }
    let [(anchor, root, BondKind::Single)] = bridges.as_slice() else {
        return Ok(None);
    };
    let (mut cap, _) = fragment(g, &ring, anchor);
    cap.assumptions.clear();
    for x in &mut cap.atoms {
        if x.id == **anchor || x.id == senior.organyl {
            if x.atomic_number != 6 || x.implicit_hydrogens != 0 || **anchor == senior.organyl {
                return Ok(None);
            }
            x.implicit_hydrogens = 1;
        }
    }
    if !crate::chemistry::same_mancude_monocycle_representation(&cap, &pyridine()?)
        .map_err(|m| invalid(&m))?
    {
        return Ok(None);
    }
    let mut path = n_first(&cap).ok_or_else(|| invalid("missing pyridine nitrogen"))?;
    let key = |p: &[String]| (position(p, &senior.organyl), position(p, anchor));
    let mut reverse = path.clone();
    reverse[1..].reverse();
    if key(&reverse) < key(&path) {
        path = reverse;
    }
    let (position, bridge) = key(&path);
    let mut allowed = parts.components[other.acid_component].clone();
    allowed.extend(phenyl);
    allowed.insert(other.oxygen.clone());
    let normalized =
        crate::chemistry::normalized_benzene_representation(g).map_err(|m| invalid(&m))?;
    let Some(child) = rooted_residue::carbon_child(&normalized, anchor, root, &allowed, 0)? else {
        return Ok(None);
    };
    if !matches!(
        &child.structure,
        SubstituentStructure::CarbonRing { aromatic: true, .. }
    ) {
        return Ok(None);
    }
    let Some(acid) = plan_acyl_substituent_with_status(
        g,
        &senior.carbon,
        &parts.components[senior.acid_component],
    )?
    else {
        return Ok(None);
    };
    Ok(Some(HeteroarylEsterPlan {
        graph: g.clone(),
        ring: path,
        bridge,
        position,
        child,
        acid,
    }))
}

// P29.3.4.1. Build the parent retaining its N-first locant map.
// P65.6.3.3.4.2 allows the graph to be interpreted even if the
// source chose the less senior ring as the free-valence parent.
fn labels(w: &str) -> Result<(usize, bool), NamingFailure> {
    let n = w
        .parse::<usize>()
        .map_err(|_| invalid("invalid six-ring locant"))?;
    if !(2..=6).contains(&n) {
        return Err(invalid(
            "substitution requires a hydrogen-bearing ring carbon",
        ));
    }
    Ok((n, ordinary_locant_spelling(w, n)))
}
fn ring_source() -> Result<(ChemicalGraphV1, Vec<String>), NamingFailure> {
    let mut g = pyridine()?;
    let path = n_first(&g).ok_or_else(|| invalid("missing pyridine numbering"))?;
    for b in &mut g.bonds {
        b.kind = BondKind::Aromatic;
    }
    g.assumptions.clear();
    Ok((g, path))
}
fn hydroxyl(g: &mut ChemicalGraphV1, id: &str) -> Result<String, NamingFailure> {
    let a = g
        .atoms
        .iter_mut()
        .find(|a| a.id == id)
        .ok_or_else(|| invalid("absent ring carbon"))?;
    if a.atomic_number != 6 || a.implicit_hydrogens != 1 {
        return Err(invalid("occupied ester site"));
    }
    a.implicit_hydrogens = 0;
    let oxygen = "ester-hydroxyl".to_string();
    g.atoms.push(AtomV1 {
        id: oxygen.clone(),
        ..atom(0, 8, 1)
    });
    g.bonds.push(BondV1 {
        id: "ester-hydroxyl-bond".into(),
        atoms: [id.into(), oxygen.clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    g.components[0].atoms.push(oxygen.clone());
    Ok(oxygen)
}
fn with_child(
    base: &ChemicalGraphV1,
    id: &str,
    child: (ChemicalGraphV1, String),
) -> Result<ChemicalGraphV1, NamingFailure> {
    attach_fragments(base, &[id], &[child], &[0])
}
pub(crate) fn analyze_source(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    if !name.contains("pyridin-") || !name.contains("phenyl") || !name.contains("oxy") {
        return Ok(None);
    }
    let Some((word, anion)) = name.rsplit_once(' ') else {
        return Ok(None);
    };
    let Some((outer, body)) = word.split_once('-') else {
        return Ok(None);
    };
    let Some((inner, tail, mark)) =
        crate::english::orthography::split_source_enclosure(body).map_err(|m| invalid(&m))?
    else {
        return Ok(None);
    };
    if !(tail == "phenyl" && inner.contains("pyridin-")
        || tail.starts_with("pyridin-") && inner.ends_with("phenyl"))
    {
        return Ok(None);
    }
    let Some(acid) = written_anion(anion)? else {
        return Ok(None);
    };
    let (outer, spelling) = labels(outer)?;
    let (mut base, path) = ring_source()?;
    let mut qualified = spelling && acid.qualified && mark == plan::derived_residue_marks(inner).0;
    let mut general = acid.general;
    let (graph, orientation) = if let Some(n) = tail
        .strip_prefix("pyridin-")
        .and_then(|s| s.strip_suffix("-yl"))
    {
        let (n, ok) = labels(n)?;
        if outer == n {
            return Err(invalid("two substitutions at one pyridine carbon"));
        }
        let Some(child) = super::super::carboxylic_polyester::written_ester_organyl(inner)? else {
            return Ok(None);
        };
        qualified &= ok && child.syntax_qualified;
        general |= child.general_form;
        let fragment = parser::carbon_child_ast_graph(&child.unit)?;
        let oxygen = hydroxyl(&mut base, &path[n - 1])?;
        let g = with_child(&base, &path[outer - 1], fragment)?;
        (
            with_child(&g, &oxygen, (acid.graph, acid.root))?,
            Some((outer, n)),
        )
    } else if tail == "phenyl" {
        let Some((oxy, link)) = inner.rsplit_once("pyridin-") else {
            return Ok(None);
        };
        let Some(link) = link.strip_suffix("-yl") else {
            return Ok(None);
        };
        let Some((n, oxy)) = oxy.split_once('-') else {
            return Ok(None);
        };
        let (n, _) = labels(n)?;
        let (link, _) = labels(link)?;
        if n == link {
            return Err(invalid("two substitutions at one pyridine carbon"));
        }
        let Some(token) = plan::ester_prefix::parse_token(oxy, false)? else {
            return Ok(None);
        };
        if token.count != 1 || !token.tail.is_empty() {
            return Err(invalid("one acyloxy site required"));
        }
        let plan::ester_prefix::SourceUnit::Acyloxy(acyl) = token.unit else {
            return Ok(None);
        };
        let oxygen = hydroxyl(&mut base, &path[n - 1])?;
        let mut pyridyl = with_child(
            &base,
            &oxygen,
            (acyl.graph().clone(), acyl.sites()[0].0.clone()),
        )?;
        pyridyl
            .atoms
            .iter_mut()
            .find(|a| a.id == path[link - 1])
            .unwrap()
            .implicit_hydrogens = 0;
        let (mut phenyl, root) =
            parser::carbon_child_ast_graph(&parser::MononuclearSubstituentAst::Phenyl)?;
        let carrier = phenyl.atoms[outer - 1].id.clone();
        let oxygen = hydroxyl(&mut phenyl, &carrier)?;
        let g = with_child(&phenyl, &root, (pyridyl, path[link - 1].clone()))?;
        (with_child(&g, &oxygen, (acid.graph, acid.root))?, None)
    } else {
        return Ok(None);
    };
    let Some(p) = plan_heteroaryl_ester(&graph)? else {
        return Ok(None);
    };
    qualified &= orientation == Some((p.bridge, p.position));
    let selected = p.render(NameKind::Preferred);
    let designation = (qualified && selected.is_ok()).then_some(if general {
        D::GeneralSystematic
    } else {
        D::Preferred
    });
    Ok(Some(OwnerSource {
        family: EsterOwnerFamily::Heteroaryl,
        graph,
        construction: Some(EsterOwnerConstruction::Heteroaryl(p)),
        designation,
        selected,
        section: SECTION,
    }))
}
