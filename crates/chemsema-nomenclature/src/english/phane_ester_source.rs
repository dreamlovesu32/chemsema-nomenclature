//! P26 phane locants bind expanded atoms, not string examples.
use super::*;
struct Builder {
    atoms: Vec<AtomV1>,
    bonds: Vec<BondV1>,
}
impl Builder {
    fn add(&mut self, z: u8, h: u8) -> usize {
        let i = self.atoms.len();
        self.atoms.push(atom(i, z, h));
        i
    }
    fn join(&mut self, a: usize, b: usize, kind: BondKind) {
        self.bonds.push(BondV1 {
            id: format!("b{}", self.bonds.len()),
            atoms: [self.atoms[a].id.clone(), self.atoms[b].id.clone()],
            kind,
            dative_direction: None,
        });
    }
    fn benzene(&mut self, sites: &[usize]) -> Result<Vec<usize>, NamingFailure> {
        if sites.iter().any(|i| !(1..=6).contains(i))
            || sites.iter().collect::<BTreeSet<_>>().len() != sites.len()
        {
            return Err(invalid("invalid or repeated benzene attachment"));
        }
        let ids = (1..=6)
            .map(|n| self.add(6, u8::from(!sites.contains(&n))))
            .collect::<Vec<_>>();
        for i in 0..6 {
            self.join(ids[i], ids[(i + 1) % 6], BondKind::Aromatic);
        }
        Ok(ids)
    }
    fn carbonyl(&mut self) -> usize {
        let c = self.add(6, 0);
        let o = self.add(8, 0);
        self.join(c, o, BondKind::Double);
        c
    }
}
impl Parent {
    fn build(&self) -> Result<ChemicalGraphV1, NamingFailure> {
        plan::check_mapped_atom_budget(
            self.length
                + 5 * self.rings.len()
                + self.oxo.len()
                + self.suffix.len()
                    * match self.term {
                        Term::Phenyl => 9,
                        Term::Alkyl(n) => n + 3,
                    },
        )?;
        let mut g = Builder {
            atoms: Vec::new(),
            bonds: Vec::new(),
        };
        let mut previous = None;
        for i in 1..=self.length {
            let (start, end) = if let Some(labels) = self.rings.get(&i) {
                let extra = self
                    .suffix
                    .iter()
                    .find(|(site, _)| *site == i)
                    .map(|(_, k)| *k);
                let mut sites = labels.clone();
                sites.extend(extra);
                let ids = g.benzene(&sites)?;
                if let Some(k) = extra {
                    let c = g.carbonyl();
                    let o = g.add(8, 0);
                    g.join(ids[k - 1], c, BondKind::Single);
                    g.join(c, o, BondKind::Single);
                    match self.term {
                        Term::Phenyl => {
                            let a = g.benzene(&[1])?[0];
                            g.join(o, a, BondKind::Single);
                        }
                        Term::Alkyl(n) => {
                            let mut last = o;
                            for j in 1..=n {
                                let a = g.add(6, if j == n { 3 } else { 2 });
                                g.join(last, a, BondKind::Single);
                                last = a;
                            }
                        }
                    }
                }
                (ids[labels[0] - 1], ids[*labels.last().unwrap() - 1])
            } else {
                let id = if self.oxa.contains(&i) {
                    g.add(8, 0)
                } else if self.oxo.contains(&i) {
                    g.carbonyl()
                } else {
                    g.add(6, 2)
                };
                (id, id)
            };
            if let Some(p) = previous {
                g.join(p, start, BondKind::Single);
            }
            previous = Some(end);
        }
        let components = vec![ComponentV1 {
            id: "phane".into(),
            atoms: g.atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }];
        let graph = ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            atoms: g.atoms,
            bonds: g.bonds,
            components,
            stereo: vec![],
            assumptions: vec![],
        };
        crate::engine::validate_public_graph_semantics(&graph)?;
        Ok(graph)
    }
}

pub(crate) fn analyze_source(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    if !name.contains("benzen") || !name.contains("phane-") || !name.ends_with("carboxylate") {
        return Ok(None);
    }
    let Some((head, body)) = name.split_once(' ') else {
        return Ok(None);
    };
    let (term, count, mut syntax) = if head == "phenyl" {
        (Term::Phenyl, 1, true)
    } else {
        let Some(w) = head.strip_prefix("di") else {
            return Ok(None);
        };
        let word = w
            .strip_prefix('(')
            .and_then(|s| s.strip_suffix(')'))
            .unwrap_or(w);
        let Some(n) = word.strip_suffix("yl").and_then(alkane::parse_alkane_root) else {
            return Ok(None);
        };
        (
            Term::Alkyl(n),
            2,
            (w != word) == multiplied_simple_enclosure(word),
        )
    };
    let Some((labels, body)) = body.split_once('-') else {
        return Ok(None);
    };
    let Some((multiplicity, body)) = body.split_once("oxo-") else {
        return Ok(None);
    };
    let Some((body, suffix)) = body.rsplit_once('-') else {
        return Ok(None);
    };
    let Some((parent, ends)) = body.rsplit_once('-') else {
        return Ok(None);
    };
    if suffix
        != if count == 1 {
            "carboxylate"
        } else {
            "dicarboxylate"
        }
    {
        return Err(invalid(
            "phane suffix multiplicity disagrees with alcohol count",
        ));
    }
    if parent.len() > 4096 {
        return Err(NamingFailure::ResourceLimit {
            resource: "phane parent bytes".into(),
            limit: 4096,
            actual: parent.len(),
            rule_area: SECTION.into(),
        });
    }
    let hydride = PhaneParentName::parse(parent).map_err(|m| invalid(&m))?;
    let SimplifiedPhaneSkeleton::Acyclic(length) = hydride.skeleton else {
        return Ok(None);
    };
    plan::check_mapped_atom_budget(length)?;
    let [amp] = hydride.amplificants.as_slice() else {
        return Ok(None);
    };
    if amp.prefix != "benzena" || !eligible(length, amp.superatoms.len()) {
        return Ok(None);
    }
    let mut rings = BTreeMap::new();
    for (&i, a) in amp.superatoms.iter().zip(&amp.attachments) {
        if !(1..=length).contains(&i)
            || a.len() != if i == 1 || i == length { 1 } else { 2 }
            || rings.insert(i, a.clone()).is_some()
        {
            return Err(invalid("inconsistent benzena attachment positions"));
        }
    }
    if !rings.contains_key(&1) || !rings.contains_key(&length) {
        return Err(invalid("missing terminal ring"));
    }
    let mut oxa = Vec::new();
    let mut oxo = Vec::new();
    let mut used = rings.keys().copied().collect::<BTreeSet<_>>();
    for a in &hydride.replacements {
        let n = a.locant.number;
        if a.prefix != "oxa" || a.locant.letter.is_some() || a.locant.primes != 0 {
            return Ok(None);
        }
        if !(1..=length).contains(&n) || !used.insert(n) {
            return Err(invalid("invalid or occupied replacement site"));
        }
        oxa.push(n);
    }
    for x in labels.split(',') {
        let n = x
            .parse::<usize>()
            .map_err(|_| invalid("invalid oxo locant"))?;
        if !(1..=length).contains(&n) || !used.insert(n) {
            return Err(invalid("invalid or occupied oxo site"));
        }
        syntax &= ordinary_locant_spelling(x, n);
        oxo.push(n);
    }
    if alkane::prefix_multiplier(oxo.len(), false).as_deref() != Some(multiplicity) {
        return Err(invalid("oxo count disagrees with multiplier"));
    }
    let mut suffix = Vec::new();
    for w in ends.split(',') {
        let (a, b) = w.split_at(w.bytes().take_while(u8::is_ascii_digit).count());
        let i = a
            .parse::<usize>()
            .map_err(|_| invalid("invalid superatom locant"))?;
        let k = orthography::parse_superscript_number(b)
            .map_err(|m| invalid(&m))?
            .ok_or_else(|| invalid("missing local locant"))?;
        if i != 1 && i != length || suffix.iter().any(|(n, _)| *n == i) {
            return Err(invalid("invalid terminal composite ester locant"));
        }
        syntax &= ordinary_locant_spelling(a, i) && b == orthography::superscript_number(k);
        suffix.push((i, k));
    }
    if suffix.len() != count {
        return Err(invalid("wrong number of carboxylate sites"));
    }
    let written = Parent {
        length,
        rings,
        oxa,
        oxo,
        suffix,
        term,
    };
    let graph = written.build()?;
    let Some(plan) = plan_phane_ester(&graph)? else {
        return Err(failure("unresolved phane ester topology"));
    };
    syntax &= written == plan.parent
        && amp.superatoms == written.hydride().amplificants[0].superatoms
        && hydride.render().map_err(|m| invalid(&m))? == parent;
    let selected = plan.render(NameKind::Preferred);
    Ok(Some(OwnerSource {
        family: EsterOwnerFamily::Phane,
        graph,
        construction: Some(EsterOwnerConstruction::Phane(plan)),
        designation: syntax.then_some(D::Preferred),
        selected,
        section: SECTION,
    }))
}
