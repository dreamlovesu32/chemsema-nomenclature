//! P-22/P-64.5/.6/P-65.6.3.5/P-66.1.5.1: physical cyclic parents and complete children.
use super::*;
use crate::english::{amine_plan, organic_parser as parser, plan, rooted_residue};

#[derive(Debug, Clone)]
pub struct CyclicPseudoketonePlan {
    graph: ChemicalGraphV1,
    pub ring: Vec<String>,
    pub ring_element: u8,
    pub double_atom: String,
    pub double_element: u8,
    /// P-41/P-65.1: (ring site, acid carbon, oxo, OH).
    pub external_acids: Vec<(String, String, String, String)>,
    pub ring_double_bond: Option<[String; 2]>,
    pub carbonyls: Vec<(String, String)>,
    pub substituents: Vec<SubstituentAttachment>,
}
// P-22.2.2.1/Table2.4/.5: one group16 skeletal replacement prefix
// and the saturated Hantzsch-Widman stem; P-22.2.3 for larger cycles.
fn cyclic_stem(size: usize, element: u8) -> String {
    // P-22.2.1/.2: retained pyrrolidine and piperidine, Hantzsch-Widman
    // through ten members inclusive. P-66.1.5.1 shows 1-aza with a suffix.
    if element == 7 && size <= 10 {
        return match size {
            3 => "aziridin",
            4 => "azetidin",
            5 => "pyrrolidin",
            6 => "piperidin",
            7 => "azepan",
            8 => "azocan",
            9 => "azonan",
            10 => "azecan",
            _ => unreachable!(),
        }
        .into();
    }
    let prefix = match element {
        7 => "az",
        8 => "ox",
        16 => "thi",
        34 => "selen",
        52 => "tellur",
        _ => unreachable!(),
    };
    if size <= 10 {
        format!(
            "{prefix}{}",
            match size {
                3 => "iran",
                4 => "etan",
                5 => "olan",
                6 => "an",
                7 => "epan",
                8 => "ocan",
                9 => "onan",
                10 => "ecan",
                _ => unreachable!(),
            }
        )
    } else {
        format!(
            "1-{prefix}acyclo{}an",
            plan::carbon_root(size).expect("checked cycle size")
        )
    }
}
fn cyclic_word(size: usize, element: u8, z: u8, locant: usize) -> String {
    let stem = cyclic_stem(size, element);
    // P-14.3.4.4/.6: the two carbon atoms of this single-heteroatom
    // three-cycle are equivalent; moving/interchanging suffix and children
    // cannot yield another constitutional isomer. Omit the suffix locant too.
    if size == 3 && element != 7 {
        return if z == 8 {
            format!("{stem}one")
        } else {
            format!(
                "{stem}e{}",
                match z {
                    16 => "thione",
                    34 => "selone",
                    52 => "tellone",
                    _ => unreachable!(),
                }
            )
        };
    }
    if z == 8 {
        format!("{stem}-{locant}-one")
    } else {
        format!(
            "{stem}e-{locant}-{}",
            match z {
                16 => "thione",
                34 => "selone",
                52 => "tellone",
                _ => unreachable!(),
            }
        )
    }
}
impl CyclicPseudoketonePlan {
    fn nitrogen_result(&self, name: String, kind: NameKind) -> NamingResult {
        let mut decisions = vec![self.mapping_decision()];
        if kind == NameKind::Preferred {
            decisions.push(RuleDecision {
                rule_id:"en.iupac2013.p64.mapped-cyclic-pseudoketone".into(),
                source_section:"P-64.3.1/P-64.7.1".into(),
                summary:format!("kept the ring carbonyls {:?} as suffixes before subordinate hydroxy and amino groups",self.carbonyls),
            });
        }
        NamingResult {
            name,
            kind,
            language: NamingLanguage::English,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: vec![],
        }
    }
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub(super) fn is_anhydride(&self) -> bool {
        self.ring_element == 8 && self.carbonyls.len() == 2
    }
    pub(crate) fn is_imide(&self) -> bool {
        self.ring_element == 7 && self.carbonyls.len() == 2
    }
    pub(crate) fn has_acid(&self) -> bool {
        !self.external_acids.is_empty()
    }
    fn acid_scope(&self) -> Option<NamingFailure> {
        // P-100/P-103.1.1.2: proline and its oxo derivatives.
        if self.ring_element == 7 && self.ring.len() == 5 && self.suffix_locants().contains(&2) {
            return crate::english::general::preferred_name_domain_issue(
                crate::english::general::PreferredNameDomain::NaturalProductWithoutSelectedPin,
            );
        }
        None
    }
    fn suffix_locants(&self) -> Vec<usize> {
        if self.has_acid() {
            let mut locants = self
                .external_acids
                .iter()
                .map(|(site, ..)| self.ring.iter().position(|a| a == site).unwrap() + 1)
                .collect::<Vec<_>>();
            locants.sort_unstable();
            return locants;
        }
        let mut locants = self
            .carbonyls
            .iter()
            .map(|(carbon, _)| self.ring.iter().position(|a| a == carbon).unwrap() + 1)
            .collect::<Vec<_>>();
        locants.sort_unstable();
        locants
    }
    // P-14.4/P-22/P-65.7.7.1: principal suffixes precede detachable
    // prefix sets, then the citation-order locants decide a remaining tie.
    fn numbering_key(&self) -> Result<(Vec<usize>, Vec<usize>, Vec<usize>), NamingFailure> {
        let prefixes = self
            .substituents
            .iter()
            .map(|s| {
                let word = plan::residue_branch_word(s)?;
                Ok(crate::english::alkane::Substituent {
                    locant: self.ring.iter().position(|a| a == &s.parent_atom).unwrap() + 1,
                    alphabet_key: word.clone(),
                    base_name: word,
                    complex: plan::residue_branch_complex(s),
                })
            })
            .collect::<Result<Vec<_>, NamingFailure>>()?;
        let groups = crate::english::alkane::group_substituents(&prefixes);
        let mut all = prefixes.iter().map(|p| p.locant).collect::<Vec<_>>();
        all.sort_unstable();
        Ok((
            self.suffix_locants(),
            all,
            groups.iter().flat_map(|g| g.locants.clone()).collect(),
        ))
    }
    pub(super) fn mapping_decision(&self) -> RuleDecision {
        let mut decision = trace(
            "P-22/P-64.3.1/P-64.5.2.1/P-65.6.3.5.1/P-65.7.7.1",
            &format!(
                "mapped numbered physical cycle {:?}, actual suffix carbon/terminal atoms {:?}, and child (parent, root) bindings {:?}",
                self.ring,
                self.carbonyls,
                self.substituents
                    .iter()
                    .map(|s| (&s.parent_atom, &s.attachment_atom))
                    .collect::<Vec<_>>()
            ),
        );
        if self.is_imide() {
            decision.rule_id = "en.iupac2013.p66.2.1.mapped-imide".into();
            decision.source_section = "P-66.2.1/P-22/P-14.4/P-64.3.1/P-16".into();
        } else if self.ring_element == 7 {
            decision.rule_id = "en.iupac2013.p66.1.5.1.mapped-lactam".into();
            decision.source_section = "P-66.1.5.1/P-22/P-14.4/P-64.5.2.1/P-16".into();
        }
        if self.ring_element == 7
            && self.graph.bonds.iter().any(|b| {
                b.kind == BondKind::Double
                    && b.atoms.iter().any(|id| {
                        self.graph
                            .atoms
                            .iter()
                            .any(|a| &a.id == id && a.atomic_number == 8)
                    })
                    && !self.carbonyls.iter().any(|(_, o)| b.atoms.contains(o))
            })
        {
            decision.source_section.push_str("/P-64.5.2.1/P-52.2.8");
        }
        if self.has_acid() {
            decision.rule_id = "en.iupac2013.p64.5.2.1.external-acid".into();
            decision.source_section = "P-64.5.2.1/P-41/P-65.1/P-22/P-14.4".into();
            decision.summary = format!(
                "ranked external acid sites {:?} before ring oxo prefixes {:?} on {:?}",
                self.external_acids, self.carbonyls, self.ring
            );
        }
        if let Some(edge) = &self.ring_double_bond {
            decision
                .source_section
                .push_str("/P-22.2.1/P-14.7.1/P-58.2.4");
            decision
                .summary
                .push_str(&format!("; retained actual ring double bond {:?}", edge));
        }
        decision
    }
    // P-14.3.4.5/.6: prefix omission is independent of whether the
    // selected complete structural unit also requires its suffix locant.
    fn omit_prefix_locants(&self) -> Result<bool, NamingFailure> {
        // P-14.3.4.6: only a divalent heteroatom leaves one position.
        if self.has_acid() {
            return Ok(false);
        }
        if self.ring_element != 7 && self.ring.len() == 3 {
            return Ok(true);
        }
        // P-14.3.4.5: exhaustive uniform substitution includes the N-H
        // of the parent. Compare complete child words, independent of IDs.
        let capacity = 2
            * (self.ring.len()
                - 1
                - self.carbonyls.len()
                - usize::from(self.ring_double_bond.is_some()))
            + usize::from(self.ring_element == 7);
        if self.substituents.len() != capacity || capacity == 0 {
            return Ok(false);
        }
        let word = plan::residue_branch_word(&self.substituents[0])?;
        for child in self.substituents.iter().skip(1) {
            if plan::residue_branch_word(child)? != word {
                return Ok(false);
            }
        }
        Ok(true)
    }
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        if kind == NameKind::Retained {
            return Err(failure(
                "complete cyclic pseudoketone has no retained designation in this construction",
            ));
        }
        if self.ring_element == 7
            && !self.is_imide()
            && kind == NameKind::Systematic
            && self.substituents.is_empty()
        {
            let n = self.ring.len() - 1;
            return Ok(
                self.nitrogen_result(format!("{}ano-{n}-lactam", plan::carbon_root(n)?), kind)
            );
        }
        // P-65.6.3.5.1 method2 is retained here for the existing unsubstituted
        // O-lactones only; do not drop actual branches to reuse that spelling.
        if kind == NameKind::Systematic
            && self.ring_element == 8
            && self.double_element == 8
            && self.substituents.is_empty()
            && !self.is_anhydride()
        {
            let n = self.ring.len() - 1;
            return Ok(result(
                format!("{}ano-{n}-lactone", plan::carbon_root(n)?),
                NameKind::Systematic,
                "P-65.6.3.5.1",
            ));
        }
        // P-65.7.7.1(2): restore both acid ends in a private view.
        // The actual single-O ring remains the source of the PIN.
        if kind == NameKind::Systematic && self.is_anhydride()
            && !self.has_acid() && self.ring_double_bond.is_none()
            && self.graph.atoms.iter().all(|a| matches!(a.atomic_number,6|8|9|17|35|53))
        {
            let mut acid = self.graph.clone();
            let bridge = &self.ring[0];
            let left = &self.ring[1];
            let right = self.ring.last().ok_or_else(||invalid("empty anhydride ring"))?;
            acid.bonds.retain(|b| !(b.atoms.contains(bridge) && b.atoms.contains(right)));
            acid.atoms.iter_mut().find(|a|a.id==*bridge)
                .ok_or_else(||invalid("missing anhydride oxygen"))?.implicit_hydrogens = 1;
            let oh = crate::english::acid_replacement::attach(&mut acid,right,8);
            crate::engine::validate_public_graph_semantics(&acid)?;
            if let Some(parent) = crate::english::p65_anhydrides_simple::acid_plan(
                &acid, &[(left,bridge),(right,&oh)])?
                && parent.parent_family() == plan::ParentFamily::SaturatedCarbonChain
                && parent.numbering().len()+1 == self.ring.len()
            {
                let word = parent.render()?.name;
                if let Some(stem) = word.strip_suffix("anedioic acid") {
                    let mut named = result(format!("{stem}anedioic anhydride"),
                        NameKind::Systematic, "P-65.7.7.1");
                    named.decisions.push(self.mapping_decision());
                    return Ok(named);
                }
            }
        }
        let mut prefixes = vec![];
        let mut derived = BTreeSet::new();
        for attachment in &self.substituents {
            let word = plan::residue_branch_word(attachment)?;
            let complex = plan::residue_branch_complex(attachment);
            if complex {
                derived.insert(word.clone());
            }
            let locant = self
                .ring
                .iter()
                .position(|id| id == &attachment.parent_atom)
                .ok_or_else(|| failure("cyclic child lost its actual parent map"))?
                + 1;
            prefixes.push(crate::english::alkane::Substituent {
                locant,
                alphabet_key: word.clone(),
                base_name: word,
                complex,
            });
        }
        // P-14.5/P-16: only writing follows selection; shared complete
        // branch words determine citation and derived enclosing marks.
        let groups = crate::english::alkane::group_substituents(&prefixes);
        let simple_locanted = plan::simple_locanted_residue_words(&self.substituents)?;
        let prefix = if self.omit_prefix_locants()? {
            // P-16.5.1.3.2: the actual three-cycle has one parent
            // substitution position, shared with the ordinary parent grammar.
            plan::render_unlocanted_residue_groups(
                &groups,
                &derived,
                &simple_locanted,
                self.ring_element != 7 && self.ring.len() == 3,
            )
        } else {
            plan::render_derived_residue_groups(&groups, &derived, &simple_locanted)
        }
        .ok_or_else(|| failure("cyclic child multiplier outside current lexical vocabulary"))?;
        let parent = if self.has_acid() {
            let locants = self.suffix_locants();
            let multiplier = crate::english::alkane::prefix_multiplier(locants.len(), false)
                .ok_or_else(|| failure("acid multiplicity"))?;
            format!(
                "{}e-{}-{multiplier}carboxylic acid",
                cyclic_stem(self.ring.len(), self.ring_element),
                locants
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(",")
            )
        } else if self.ring_double_bond.is_some() {
            // P-22.2.1/P-14.7.1/P-58.2.4: indicated hydrogen belongs
            // to the parent before N-substitution. Both carbonyls remain.
            let root = if self.is_imide() {
                "1H-pyrrole"
            } else {
                "furan"
            };
            format!("{root}-2,5-dione")
        } else if self.carbonyls.len() == 2 {
            // P-64.3.1/P-65.7.7.1: both carbonyls belong to the
            // physical heterocyclic parent, not two separate ester arms.
            format!(
                "{}e-{}-dione",
                cyclic_stem(self.ring.len(), self.ring_element),
                self.suffix_locants()
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(",")
            )
        } else {
            cyclic_word(self.ring.len(), self.ring_element, self.double_element, 2)
        };
        let name = if prefix.is_empty() {
            parent
        } else {
            format!(
                "{prefix}{}{parent}",
                if parent.starts_with(|c: char| c.is_ascii_digit()) {
                    "-"
                } else {
                    ""
                }
            )
        };
        if self.has_acid() {
            let mut result = NamingResult {
                name,
                kind: NameKind::Preferred,
                language: NamingLanguage::English,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: vec![self.mapping_decision()],
                warnings: vec![],
            };
            if let Some(issue) = self.acid_scope() {
                if kind != NameKind::Systematic {
                    return Err(issue);
                }
                result.kind = NameKind::Systematic;
                result.warnings.push(format!("{issue:?}"));
            }
            return Ok(result);
        }
        if self.ring_element == 7 {
            return Ok(self.nitrogen_result(name, NameKind::Preferred));
        }
        let section = if self.is_anhydride() {
            "P-65.7.7.1/P-64.3.1/P-22.2.2/P-22.2.3/P-14.4/P-16"
        } else {
            "P-65.6.3.5.1/P-22.2.2/P-22.2.3/P-64.5.2.1/P-64.6/P-14.3.4/P-16"
        };
        let mut named = result(name, NameKind::Preferred, section);
        named.decisions.push(self.mapping_decision());
        Ok(named)
    }
}

/// P-22/P-65.6.3.5/P-66.1.5.1: leaf pruning extracts the actual single cycle.
/// Multiple/fused cycles require their own parent algorithms, not an atom list.
fn physical_cycle(g: &ChemicalGraphV1) -> Option<BTreeSet<String>> {
    let mut core = g
        .atoms
        .iter()
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    loop {
        let leaves = core
            .iter()
            .filter(|id| {
                adjacent(g, id)
                    .iter()
                    .filter(|(a, _)| core.contains(&a.id))
                    .count()
                    < 2
            })
            .cloned()
            .collect::<Vec<_>>();
        if leaves.is_empty() {
            break;
        }
        for id in leaves {
            core.remove(&id);
        }
    }
    // P-66.2.1/P-29: an N-organyl imide may have a pendant cycle.
    // Cut only the N-to-child bridge; both acyl sites must remain on
    // the same physical ring. Fused and multiply attached paths stay out.
    let mut cuts = Vec::new();
    for n in g
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 7 && core.contains(&a.id))
    {
        let neighbors = adjacent(g, &n.id);
        let carbonyls = neighbors
            .iter()
            .filter(|(c, k)| {
                c.atomic_number == 6
                    && *k == BondKind::Single
                    && core.contains(&c.id)
                    && adjacent(g, &c.id)
                        .iter()
                        .any(|(a, b)| a.atomic_number == 8 && *b == BondKind::Double)
            })
            .map(|(a, _)| a.id.clone())
            .collect::<BTreeSet<_>>();
        if carbonyls.len() != 2 {
            continue;
        }
        for (child, kind) in neighbors {
            if kind != BondKind::Single
                || child.atomic_number != 6
                || !core.contains(&child.id)
                || carbonyls.contains(&child.id)
            {
                continue;
            }
            let branch = rooted_residue::component(g, &child.id, &n.id, &core);
            if branch.is_disjoint(&carbonyls) {
                cuts.push(branch);
            }
        }
    }
    if cuts.len() > 1 {
        return None;
    }
    if let Some(branch) = cuts.pop() {
        core.retain(|a| !branch.contains(a));
    }
    if core.len() < 3
        || plan::carbon_root(core.len()).is_err()
        || core.iter().any(|id| {
            adjacent(g, id)
                .iter()
                .filter(|(a, _)| core.contains(&a.id))
                .count()
                != 2
        })
    {
        return None;
    }
    Some(core)
}
pub type CyclicEsterPlan = CyclicPseudoketonePlan;
pub fn plan_cyclic(g: &ChemicalGraphV1) -> Result<Option<CyclicEsterPlan>, NamingFailure> {
    Ok(plan_pseudoketone(g)?.filter(|p| !p.has_acid() && p.ring_element != 7))
}
pub(crate) fn plan_lactam(
    g: &ChemicalGraphV1,
) -> Result<Option<CyclicPseudoketonePlan>, NamingFailure> {
    Ok(plan_pseudoketone(g)?.filter(|p| !p.has_acid() && p.ring_element == 7 && !p.is_imide()))
}
pub(crate) fn plan_pseudoketone(
    g: &ChemicalGraphV1,
) -> Result<Option<CyclicPseudoketonePlan>, NamingFailure> {
    // P-12/P-14.1: exported plans must preserve actual valence and H,
    // including callers that did not first enter the public graph facade.
    crate::engine::validate_public_graph_semantics(g)?;
    // P-12.4: descriptors/components remain in scope but cannot be erased.
    if !closed(g) || g.atoms.len() > 256 {
        return Ok(None);
    }
    let Some(core) = physical_cycle(g) else {
        return Ok(None);
    };
    let hetero = g
        .atoms
        .iter()
        .filter(|a| core.contains(&a.id) && a.atomic_number != 6)
        .collect::<Vec<_>>();
    let [hetero] = hetero.as_slice() else {
        return Ok(None);
    };
    if hetero.atomic_number == 7 {
        if hetero.implicit_hydrogens > 1 {
            return Ok(None);
        }
    } else if !matches!(hetero.atomic_number, 8 | 16 | 34 | 52) || hetero.implicit_hydrogens != 0 {
        return Ok(None);
    }
    let internal = g
        .bonds
        .iter()
        .filter(|b| b.atoms.iter().all(|id| core.contains(id)) && b.kind != BondKind::Single)
        .collect::<Vec<_>>();
    let ring_double_bond = match internal.as_slice() {
        [] => None,
        [b] if core.len() == 5 && b.kind == BondKind::Double => Some(b.atoms.clone()),
        _ => return Ok(None),
    };
    let candidates = adjacent(g, &hetero.id)
        .into_iter()
        .filter(|(a, k)| core.contains(&a.id) && a.atomic_number == 6 && *k == BondKind::Single)
        .flat_map(|(carbon, _)| {
            adjacent(g, &carbon.id)
                .into_iter()
                .filter(|(a, k)| {
                    !core.contains(&a.id)
                        && matches!(a.atomic_number, 8 | 16 | 34 | 52)
                        && *k == BondKind::Double
                        && adjacent(g, &a.id).len() == 1
                        && a.implicit_hydrogens == 0
                })
                .map(move |(double, _)| (carbon, double))
        })
        .collect::<Vec<_>>();
    let Some((carbon, double)) = candidates.first() else {
        return Ok(None);
    };
    // P-64.3.1/P-65.7.7.1: the two adjacent C(=O) sites on one
    // ring oxygen define a real cyclic monoanhydride. Other mixed suffix
    // families still need their own complete principal-group comparison.
    // P-66.1.5.1/P-66.2.1: one or two actual adjacent carbonyls
    // on ring nitrogen. Thio analogues require a separate rule.
    if hetero.atomic_number == 7 && candidates.iter().any(|(_, d)| d.atomic_number != 8) {
        return Ok(None);
    }
    let paired = candidates.len() == 2
        && (hetero.atomic_number == 7 || hetero.atomic_number == 8 && core.len() >= 4)
        && candidates.iter().all(|(_, d)| d.atomic_number == 8);
    if ring_double_bond.is_some() && !paired {
        return Ok(None);
    }
    if candidates.len() != 1 && !paired {
        return Ok(None);
    }
    let owned = candidates
        .iter()
        .map(|(c, _)| c.id.clone())
        .collect::<BTreeSet<_>>();
    // P-41/P-64.5.2.1/P-65.6.3.5.1: an acid/ester/nitrile/amide or
    // competing carbonyl needs an actual class/parent comparison first.
    let facts = crate::chemistry::functional_occurrences(g).map_err(|m| invalid(&m))?;
    let mut external_acids = Vec::new();
    let mut acid_atoms = BTreeSet::new();
    for f in &facts {
        if let crate::chemistry::FunctionalOccurrence::Carboxyl {
            carbon,
            oxo,
            hydroxy,
        } = f
        {
            if ring_double_bond.is_some()
                || !matches!(hetero.atomic_number, 7 | 8)
                || double.atomic_number != 8
                || core.len() > 10
            {
                return Ok(None);
            }
            let sites = adjacent(g, carbon)
                .into_iter()
                .filter(|(a, k)| {
                    core.contains(&a.id) && a.atomic_number == 6 && *k == BondKind::Single
                })
                .collect::<Vec<_>>();
            let [(site, _)] = sites.as_slice() else {
                return Ok(None);
            };
            external_acids.push((
                site.id.clone(),
                carbon.clone(),
                oxo.clone(),
                hydroxy.clone(),
            ));
            acid_atoms.extend([carbon.clone(), oxo.clone(), hydroxy.clone()]);
        }
    }
    let acid = !external_acids.is_empty();
    if external_acids.len() > 20 {
        return Ok(None);
    }
    // P-64.5.2.1/P-52.2.8: one external ketone can compete
    // for one suffix. The actual ring wins that tie. More suffixes,
    // terminal aldehydes and bonds to heteroatoms require other programs.
    let outside = facts
        .iter()
        .filter_map(|f| match f {
            crate::chemistry::FunctionalOccurrence::Carbonyl { carbon, .. }
                if !owned.contains(carbon) && !acid_atoms.contains(carbon) =>
            {
                Some(carbon)
            }
            _ => None,
        })
        .collect::<Vec<_>>();
    if !outside.is_empty() {
        let [site] = outside.as_slice() else {
            return Ok(None);
        };
        if acid
            || core.contains(*site)
            || hetero.atomic_number != 7
            || paired
            || adjacent(g, site)
                .iter()
                .filter(|(a, k)| a.atomic_number == 6 && *k == BondKind::Single)
                .count()
                != 2
        {
            return Ok(None);
        }
    }
    if facts.iter().any(|f| match f {
        crate::chemistry::FunctionalOccurrence::PrimaryCarboxamide { .. }
        | crate::chemistry::FunctionalOccurrence::Nitrile { .. } => true,
        crate::chemistry::FunctionalOccurrence::Ester { carbon: c, .. }
        | crate::chemistry::FunctionalOccurrence::ChalcogenEster { carbon: c, .. } => {
            !owned.contains(c)
        }
        _ => false,
    }) {
        return Ok(None);
    }
    // P-22/P-14.4/P-65: heteroatom1, suffix carbon2; walk real bonds.
    let mut ring = vec![hetero.id.clone(), carbon.id.clone()];
    while ring.len() < core.len() {
        let previous = &ring[ring.len() - 2];
        let next = adjacent(g, ring.last().unwrap())
            .into_iter()
            .filter(|(a, _)| core.contains(&a.id) && &a.id != previous)
            .collect::<Vec<_>>();
        let [(next, kind)] = next.as_slice() else {
            return Ok(None);
        };
        if *kind != BondKind::Single && (ring.len() != 3 || *kind != BondKind::Double) {
            return Ok(None);
        }
        if ring.contains(&next.id) {
            return Ok(None);
        }
        ring.push(next.id.clone());
    }
    if !adjacent(g, ring.last().unwrap())
        .iter()
        .any(|(a, k)| a.id == hetero.id && *k == BondKind::Single)
    {
        return Ok(None);
    }
    let suffix_atoms = candidates
        .iter()
        .map(|(_, d)| d.id.clone())
        .collect::<BTreeSet<_>>();
    let mut covered = core.clone();
    covered.extend(suffix_atoms.iter().cloned());
    covered.extend(acid_atoms.iter().cloned());
    let mut substituents = vec![];
    if acid {
        for (c, o) in &candidates {
            substituents.push(SubstituentAttachment {
                parent_atom: c.id.clone(),
                attachment_atom: o.id.clone(),
                structure: SubstituentStructure::Oxo {
                    oxygen: o.id.clone(),
                },
            });
        }
    }
    let allowed = g
        .atoms
        .iter()
        .filter(|a| !covered.contains(&a.id))
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    for parent in &ring {
        for (atom, kind) in adjacent(g, parent) {
            if core.contains(&atom.id)
                || suffix_atoms.contains(&atom.id)
                || acid_atoms.contains(&atom.id)
            {
                continue;
            }
            if parent == &hetero.id
                && (kind != BondKind::Single
                    || !(atom.atomic_number == 6
                        || paired
                            && (matches!(atom.atomic_number, 9 | 17 | 35 | 53)
                                || atom.atomic_number == 8 && atom.implicit_hydrogens == 1)))
            {
                return Ok(None);
            }
            if covered.contains(&atom.id) {
                return Ok(None);
            }
            let (attachment, atoms) = match atom.atomic_number {
                6 => {
                    let atoms = rooted_residue::component(g, &atom.id, parent, &allowed);
                    let Some(child) = rooted_residue::carbon_child(g, parent, &atom.id, &atoms, 0)?
                    else {
                        return Ok(None);
                    };
                    (child, atoms)
                }
                7 if kind == BondKind::Single => {
                    // P-62.2.3: keep every actual N-bound child below
                    // the more senior cyclic pseudoketone suffix.
                    let Some((children, atoms)) =
                        amine_plan::subordinate_amino_children(g, &atom.id, parent)?
                    else {
                        return Ok(None);
                    };
                    let structure = if children.is_empty() {
                        SubstituentStructure::Amino {
                            nitrogen: atom.id.clone(),
                        }
                    } else {
                        SubstituentStructure::SubstitutedAmino {
                            nitrogen: atom.id.clone(),
                            children,
                        }
                    };
                    (
                        SubstituentAttachment {
                            parent_atom: parent.clone(),
                            attachment_atom: atom.id.clone(),
                            structure,
                        },
                        atoms,
                    )
                }
                8 if kind == BondKind::Single
                    && atom.implicit_hydrogens == 1
                    && adjacent(g, &atom.id).len() == 1 =>
                // P-63.1/P-65.6.3.5.1: actual OH is hydroxy here.
                {
                    (
                        SubstituentAttachment {
                            parent_atom: parent.clone(),
                            attachment_atom: atom.id.clone(),
                            structure: SubstituentStructure::Hydroxy {
                                oxygen: atom.id.clone(),
                            },
                        },
                        BTreeSet::from([atom.id.clone()]),
                    )
                }
                8 | 16 | 34 | 52 if kind == BondKind::Single => {
                    // P-63.2.2: share the complete actual carrier child.
                    let Some(child) =
                        plan::chalcogen_residue::attachment(g, parent, &atom.id, &allowed, 0)?
                    else {
                        return Ok(None);
                    };
                    let SubstituentStructure::ChalcogenEther { atoms, .. } = &child.structure
                    else {
                        unreachable!()
                    };
                    let mut atoms = atoms.iter().cloned().collect::<BTreeSet<_>>();
                    atoms.insert(atom.id.clone());
                    (child, atoms)
                }
                9 | 17 | 35 | 53
                    if kind == BondKind::Single
                        && atom.implicit_hydrogens == 0
                        && adjacent(g, &atom.id).len() == 1 =>
                // P-61.3: a terminal actual halogen prefix.
                {
                    (
                        SubstituentAttachment {
                            parent_atom: parent.clone(),
                            attachment_atom: atom.id.clone(),
                            structure: SubstituentStructure::Halogen {
                                atomic_number: atom.atomic_number,
                                atom: atom.id.clone(),
                            },
                        },
                        BTreeSet::from([atom.id.clone()]),
                    )
                }
                _ => return Ok(None),
            };
            if atoms.iter().any(|a| covered.contains(a)) {
                return Ok(None);
            }
            covered.extend(atoms);
            substituents.push(attachment);
        }
    }
    if covered.len() != g.atoms.len() {
        return Ok(None);
    }
    let mut plan = CyclicPseudoketonePlan {
        graph: g.clone(),
        ring,
        ring_element: hetero.atomic_number,
        external_acids,
        ring_double_bond,
        double_atom: double.id.clone(),
        double_element: double.atomic_number,
        carbonyls: candidates
            .iter()
            .map(|(c, d)| (c.id.clone(), d.id.clone()))
            .collect(),
        substituents,
    };
    if paired || acid {
        let mut reversed = plan.clone();
        reversed.ring = std::iter::once(plan.ring[0].clone())
            .chain(plan.ring[1..].iter().rev().cloned())
            .collect();
        match plan.numbering_key()?.cmp(&reversed.numbering_key()?) {
            std::cmp::Ordering::Greater => plan = reversed,
            std::cmp::Ordering::Equal => {
                if !numbered_equivalent(g, &plan.ring, &reversed.ring)? {
                    return Err(NamingFailure::Unresolved {
                        message: "cyclic suffix/prefix criteria leave nonequivalent numberings"
                            .into(),
                        rule_area: if plan.is_imide() {
                            "P-14.4/P-66.2.1"
                        } else {
                            "P-14.4/P-65.7.7.1"
                        }
                        .into(),
                        causes: vec![],
                    });
                }
            }
            _ => (),
        }
        if paired {
            plan.double_atom = plan
                .carbonyls
                .iter()
                .find(|(c, _)| c == &plan.ring[1])
                .unwrap()
                .1
                .clone();
        }
    }
    plan.render(if acid {
        NameKind::Systematic
    } else {
        NameKind::Preferred
    })?;
    Ok(Some(plan))
}

// P-14.4: a tie permits an internal representative only after a complete
// atom-colored chemical isomorphism proves the numbered graphs equivalent.
fn numbered_equivalent(
    g: &ChemicalGraphV1,
    left: &[String],
    right: &[String],
) -> Result<bool, NamingFailure> {
    let colors = |ring: &[String]| {
        ring.iter()
            .enumerate()
            .map(|(i, id)| (id.clone(), i + 1))
            .collect::<std::collections::HashMap<_, _>>()
    };
    g.is_isomorphic_to_with_atom_colors(g, &colors(left), &colors(right))
        .map_err(|m| invalid(&m))
}

fn acid_source(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    let Some(body) = name.strip_suffix("carboxylic acid") else {
        return Ok(None);
    };
    if !body.contains("oxo") {
        return Ok(None);
    }
    let Some((stem, multiplier)) = body.rsplit_once('-') else {
        return Ok(None);
    };
    let Some((parent, numbers)) = stem.rsplit_once('-') else {
        return Ok(None);
    };
    let Ok(locants) = numbers
        .split(',')
        .map(str::parse::<usize>)
        .collect::<Result<Vec<_>, _>>()
    else {
        return Ok(None);
    };
    if crate::english::alkane::prefix_multiplier(locants.len(), false).as_deref()
        != Some(multiplier)
    {
        return Ok(None);
    }
    for size in 3..=10 {
        for z in [7, 8] {
            let Some(prefix) = parent.strip_suffix(&format!("{}e", cyclic_stem(size, z))) else {
                continue;
            };
            if locants.iter().any(|&l| l < 2 || l > size) {
                return Err(invalid("external acid locant must designate a ring carbon"));
            }
            let syntax = locants.windows(2).all(|w| w[0] <= w[1])
                && numbers
                    .split(',')
                    .zip(&locants)
                    .all(|(s, &l)| ordinary_locant_spelling(s, l));
            let Some(ast) = parser::cyclic_acid_ast(prefix, size, z, locants)? else {
                return Ok(None);
            };
            let graph = parser::graph_from_organic_ast(&ast)?;
            let Some(plan) = plan_pseudoketone(&graph)?.filter(|p| p.has_acid()) else {
                return Ok(None);
            };
            let written = graph
                .atoms
                .iter()
                .take(size)
                .map(|a| a.id.clone())
                .collect::<Vec<_>>();
            let designation = (syntax
                && !ast.unqualified_syntax
                && numbered_equivalent(&graph, &written, &plan.ring)?)
            .then_some(if ast.general_form || plan.acid_scope().is_some() {
                D::GeneralSystematic
            } else {
                D::Preferred
            });
            let selected = plan.render(NameKind::Preferred);
            return Ok(Some(OwnerSource {
                family: EsterOwnerFamily::Cyclic,
                graph,
                construction: Some(EsterOwnerConstruction::Cyclic(plan)),
                designation,
                selected,
                section: "P-64.5.2.1/P-41/P-65.1/P-22/P-14.4",
            }));
        }
    }
    Ok(None)
}

pub(super) fn analyze_source(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    if let Some(acid) = acid_source(name)? {
        return Ok(Some(acid));
    }
    let Some(parsed) = parse_cycle(name, false)? else {
        return Ok(None);
    };
    let ParsedCycle {
        graph,
        plan,
        designation,
        paired: anhydride,
    } = parsed;
    let construction = plan.map(EsterOwnerConstruction::Cyclic);
    let selected=construction.as_ref().ok_or_else(||failure("cyclic pseudoketone requires an unimplemented parent, senior-class or child comparison")).and_then(|p|p.render(NameKind::Preferred));
    Ok(Some(OwnerSource {
        family: EsterOwnerFamily::Cyclic,
        graph,
        construction,
        designation,
        selected,
        section: if anhydride {
            "P-14.4/P-22/P-64.3.1/P-65.7.7.1/P-12.4"
        } else {
            "P-14.3.4/P-22/P-64.5.2.1/P-64.6/P-65.6.3.5.1/P-12.4"
        },
    }))
}

pub(crate) fn lactam_source(
    name: &str,
) -> Result<Option<(ChemicalGraphV1, Option<D>)>, NamingFailure> {
    Ok(parse_cycle(name, true)?
        .filter(|p| !p.paired)
        .map(|p| (p.graph, p.designation)))
}
pub(crate) fn imide_source(
    name: &str,
) -> Result<Option<(ChemicalGraphV1, Option<D>)>, NamingFailure> {
    if !name.ends_with("-dione") && name != "succinimide" {
        return Ok(None);
    }
    Ok(parse_cycle(name, true)?
        .filter(|p| p.paired)
        .map(|p| (p.graph, p.designation)))
}
struct ParsedCycle {
    graph: ChemicalGraphV1,
    plan: Option<CyclicPseudoketonePlan>,
    designation: Option<D>,
    paired: bool,
}

// P-65.7.7.1(2): a single saturated alpha,omega-diacid gives a
// single bridging O. Interpret the acid numbering before closing the ring.
fn cyclic_diacid_source(name: &str) -> Result<Option<ParsedCycle>, NamingFailure> {
    use parser::{OrganicPrincipalAst as A, OrganicPrincipalGroupAtoms as Group};
    let Some(body) = name.strip_suffix(" anhydride") else {return Ok(None)};
    if body.contains(' ') {return Ok(None)}
    let word = if let Some(prefix) = body.strip_suffix("succinic") {
        // P-14.3.4.3: equivalent internal methylene sites permit
        // omission for one unlocanted prefix (V3 p.633).
        if prefix.is_empty() { "butanedioic acid".to_owned() }
        else if prefix.strip_suffix("yl").and_then(crate::english::alkane::parse_alkane_root).is_some()
            || crate::english::p65_acyl_classes::AcylLeavingClass::from_prefix(prefix).is_some_and(|c|c.is_halide()) {
            format!("2-{prefix}butanedioic acid")
        } else {return Ok(None)}
    } else if body.ends_with("anedioic") {
        format!("{body} acid")
    } else {return Ok(None)};
    let Some(ast) = parser::parse_organic_ast(&word)? else {return Ok(None)};
    if ast.family != plan::ParentFamily::SaturatedCarbonChain || !(3..=254).contains(&ast.carbons)
        || !matches!(&ast.principal,A::Polyacid{locants,external:false} if locants.as_slice()==[1,ast.carbons]) {
        return Ok(None);
    }
    let (mut graph, Some(Group::Polyacid {sites})) = parser::interpret_suffix_parent_ast(&ast)?
    else {return Ok(None)};
    let [(_,_,bridge),(right,_,leaving)] = sites.as_slice() else {return Ok(None)};
    // The inverse chain assembler emits the AST parent before its children.
    let written = graph.atoms.iter().take(ast.carbons).map(|a|a.id.clone()).collect::<Vec<_>>();
    let edge = graph.bonds.iter_mut().find(|b| b.atoms.contains(right) && b.atoms.contains(leaving))
        .ok_or_else(|| invalid("missing condensation bond"))?;
    edge.atoms = [right.clone(),bridge.clone()];
    crate::english::acid_replacement::remove_terminal(&mut graph, leaving);
    graph.atoms.iter_mut().find(|a|a.id==*bridge)
        .ok_or_else(|| invalid("missing bridging oxygen"))?.implicit_hydrogens = 0;
    crate::engine::validate_public_graph_semantics(&graph)?;
    let plan = plan_cyclic(&graph)?.filter(|p|p.is_anhydride());
    let syntax = if let Some(p) = &plan {
        !ast.unqualified_syntax && numbered_equivalent(&graph, &written, &p.ring[1..])?
    } else {false};
    Ok(Some(ParsedCycle {graph, plan, paired:true, designation:syntax.then_some(D::GeneralSystematic)}))
}
fn parse_cycle(name: &str, nitrogen: bool) -> Result<Option<ParsedCycle>, NamingFailure> {
    if !nitrogen && let Some(parsed) = cyclic_diacid_source(name)? {
        return Ok(Some(parsed));
    }
    if nitrogen && name == "succinimide" {
        return assemble_cycle(5, 7, 8, vec![2, 5], "", true, true, false);
    }
    // P-65.7.7.1/P-66.2.1: these roots carry a residual 3=4
    // bond after the two suffix operations. Read 1H before outer prefixes.
    let roots: &[(&str, bool)] = if nitrogen {
        &[("1H-pyrrole", false), ("pyrrole", true)]
    } else {
        &[("furan", false)]
    };
    for &(root, general) in roots {
        if let Some(prefix) = name.strip_suffix(&format!("{root}-2,5-dione")) {
            // P-58.2.4 and P-65.7.7.1: 3,4-dihydro removes the
            // remaining double bond before ordinary prefix attachment.
            if !nitrogen && let Some(outer) = prefix.strip_suffix("3,4-dihydro") {
                return assemble_cycle(
                    5,
                    8,
                    8,
                    vec![2, 5],
                    outer.strip_suffix('-').unwrap_or(outer),
                    outer.is_empty() || outer.ends_with('-'),
                    true,
                    false,
                );
            }
            if prefix.ends_with("hydro") || prefix.ends_with("benzo") {
                continue;
            }
            let syntax = prefix.is_empty() || prefix.ends_with('-') == root.starts_with('1');
            return assemble_cycle(
                5,
                if nitrogen { 7 } else { 8 },
                8,
                vec![2, 5],
                prefix.strip_suffix('-').unwrap_or(prefix),
                syntax,
                general,
                true,
            );
        }
    }
    if !nitrogen && let Some(word) = name.strip_suffix("maleic anhydride") {
        // P-14.3.4.3: the two alkene hydrogens are equivalent in
        // the maleic acid reference. The displayed mono-halo construction
        // binds either to the symmetry representative at parent position 3.
        if word.is_empty() {
            return assemble_cycle(5, 8, 8, vec![2, 5], "", true, true, true);
        }
        if matches!(word, "fluoro" | "chloro" | "bromo" | "iodo") {
            return assemble_cycle(5, 8, 8, vec![2, 5], &format!("3-{word}"), true, true, true);
        }
        return Ok(None);
    }
    if !name.ends_with("one") && !name.ends_with("lactam") && !name.ends_with("anhydride") {
        return Ok(None);
    }
    let mut source = None;
    // P-22.2.3/P-21.2.1: decode the actual large-ring stem or
    // acid-class carbon count, without enumerating possible molecules.
    let mut sizes = (3..=10).collect::<BTreeSet<_>>();
    if let Some((_, tail)) = name.rsplit_once("acyclo") {
        let word = tail.split('-').next().unwrap();
        if let Some(n) = word
            .trim_end_matches('e')
            .strip_suffix("an")
            .and_then(crate::english::alkane::parse_alkane_root)
        {
            sizes.insert(n);
        }
    }
    if let Some((root, _)) = name.split_once("ano-")
            && let Some(n) = crate::english::alkane::parse_alkane_root(root)
        {
        sizes.insert(n + 1);
    }
    let elements: &[u8] = if nitrogen { &[7] } else { &[8, 16, 34, 52] };
    for size in sizes
        .into_iter()
        .filter(|&n| (3..=255).contains(&n) && plan::carbon_root(n).is_ok())
    {
        let root = plan::carbon_root(size - 1)?;
        for &ring_element in elements {
            let stem = cyclic_stem(size, ring_element);
            for z in [8, 16, 34, 52] {
                if nitrogen && z != 8 {
                    continue;
                }
                let suffix = match z {
                    8 => "one",
                    16 => "thione",
                    34 => "selone",
                    _ => "tellone",
                };
                for mother in [stem.clone(), format!("{stem}e")] {
                    let Some((prefix, tail)) = name.rsplit_once(&format!("{mother}-")) else {
                        continue;
                    };
                    let Some(number) = tail.strip_suffix(&format!("-{suffix}")) else {
                        continue;
                    };
                    let Ok(locant) = number.parse::<usize>() else {
                        continue;
                    };
                    let separation = prefix.is_empty()
                        || prefix.ends_with('-')
                            == mother.starts_with(|c: char| c.is_ascii_digit());
                    let syntax = (nitrogen || size != 3)
                        && separation
                        && ordinary_locant_spelling(number, locant)
                        && mother
                            == if z == 8 {
                                stem.clone()
                            } else {
                                format!("{stem}e")
                            };
                    source = Some((
                        size,
                        ring_element,
                        z,
                        vec![locant],
                        prefix.strip_suffix('-').unwrap_or(prefix),
                        syntax,
                        false,
                    ));
                }
                // P-14.3.4.4/.6: omitted source suffix position expresses
                // the unique three-cycle operation; graph assembly still gets
                // an explicit typed carbon site, separate from source spelling.
                if size == 3 && !nitrogen {
                    for mother in [stem.clone(), format!("{stem}e")] {
                        if let Some(prefix) = name.strip_suffix(&format!("{mother}{suffix}")) {
                            let syntax = mother
                                == if z == 8 {
                                    stem.clone()
                                } else {
                                    format!("{stem}e")
                                };
                            source = Some((size, ring_element, z, vec![2], prefix, syntax, false));
                        }
                    }
                }
            }
            if nitrogen && name == format!("{root}ano-{}-lactam", size - 1) {
                source = Some((size, 7, 8, vec![2], "", true, true));
            }
            if ring_element == 8 && name == format!("{}ano-{}-lactone", root, size - 1) {
                source = Some((size, 8, 8, vec![2], "", true, true));
            }
            if nitrogen || size >= 4 && ring_element == 8 {
                // P-64.3.1/P-65.7.7.1: source locants bind real suffix
                // atoms directly. Inferior locants still construct their own graph.
                if let Some((prefix, tail)) = name.rsplit_once(&format!("{stem}e-"))
                    && let Some(numbers) = tail.strip_suffix("-dione")
                {
                    if let Ok(locants) = numbers
                        .split(',')
                        .map(str::parse::<usize>)
                        .collect::<Result<Vec<_>, _>>()
                    {
                        if locants.len() == 2 {
                            let syntax = numbers
                                .split(',')
                                .zip(&locants)
                                .all(|(s, &v)| ordinary_locant_spelling(s, v))
                                && locants.windows(2).all(|w| w[0] < w[1])
                                && (prefix.is_empty()
                                    || prefix.ends_with('-')
                                        == stem.starts_with(|c: char| c.is_ascii_digit()));
                            source = Some((
                                size,
                                ring_element,
                                8,
                                locants,
                                prefix.strip_suffix('-').unwrap_or(prefix),
                                syntax,
                                false,
                            ));
                        }
                    }
                }
            }
        }
    }
    // P-54.4.2/P-65.6.3.5.1: General retained hydrogenated O-parent.
    if !nitrogen
        && let Some((prefix, tail)) = name.rsplit_once("tetrahydrofuran-")
        && let Some(number) = tail.strip_suffix("-one")
        && let Ok(locant) = number.parse::<usize>()
    {
        source = Some((
            5,
            8,
            8,
            vec![locant],
            prefix.strip_suffix('-').unwrap_or(prefix),
            !prefix.ends_with('-') && ordinary_locant_spelling(number, locant),
            true,
        ));
    }
    let Some((size, ring_element, z, locants, prefix, syntax, general)) = source else {
        return Ok(None);
    };
    // P-66.1.5.1: non-adjacent ketones are outside the lactam domain.
    if nitrogen && locants.iter().any(|&l| l != 2 && l != size) {
        return Ok(None);
    }
    assemble_cycle(
        size,
        ring_element,
        z,
        locants,
        prefix,
        syntax,
        general,
        false,
    )
}
fn assemble_cycle(
    size: usize,
    ring_element: u8,
    z: u8,
    locants: Vec<usize>,
    prefix: &str,
    syntax: bool,
    general: bool,
    mancude: bool,
) -> Result<Option<ParsedCycle>, NamingFailure> {
    let Some(ast) =
        parser::cyclic_pseudoketone_ast(prefix, size, ring_element, &locants, z, mancude)?
    else {
        return Ok(None);
    };
    let mut syntax = syntax && !ast.unqualified_syntax;
    let general = general || ast.general_form;
    let graph = parser::graph_from_organic_ast(&ast)?;
    let plan = plan_pseudoketone(&graph)?;
    // P-14.3.4.5/.6: redundant written prefix locants cannot borrow
    // Preferred status from the selected uniformly/uniquely substituted plan.
    if let Some(plan) = &plan {
        syntax &= !plan.omit_prefix_locants()? || !prefix.starts_with(|c: char| c.is_ascii_digit());
        // The source graph assembler creates its parent atoms in AST locant
        // order before appending suffix/child atoms. These colors express
        // written positions; they are not arbitrary input storage numbering.
        let written = graph
            .atoms
            .iter()
            .take(size)
            .map(|a| a.id.clone())
            .collect::<Vec<_>>();
        syntax &= numbered_equivalent(&graph, &written, &plan.ring)?;
    }
    let designation = (syntax && plan.is_some()).then_some(if general {
        D::GeneralSystematic
    } else {
        D::Preferred
    });
    Ok(Some(ParsedCycle {
        graph,
        plan,
        designation,
        paired: locants.len() == 2,
    }))
}
