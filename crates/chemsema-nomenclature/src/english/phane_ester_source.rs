//! P26 phane locants bind expanded atoms, not string examples.
use super::super::ester_assembly::Builder;
use super::*;
fn ring_size(prefix: &str) -> Option<usize> {
    if prefix == "benzena" {
        return Some(6);
    }
    alkane::parse_alkane_root(prefix.strip_prefix("cyclo")?.strip_suffix("ana")?)
        .filter(|n| *n >= 3)
}
impl Parent {
    fn build(&self) -> Result<(ChemicalGraphV1, Vec<(String, String, String)>), NamingFailure> {
        let extra = self
            .rings
            .values()
            .try_fold(0usize, |sum, r| {
                ring_size(&r.prefix).map(|size| sum + size - 1)
            })
            .ok_or_else(|| invalid("unknown carbon ring"))?;
        plan::check_mapped_atom_budget(
            self.length
                + extra
                + self.oxo.len()
                + match self.term {
                    Term::Phenyl => 9,
                    Term::Diester => 6,
                },
        )?;
        let mut g = Builder {
            atoms: Vec::new(),
            bonds: Vec::new(),
        };
        let mut previous = None;
        let mut ports = Vec::new();
        for i in 1..=self.length {
            let (start, end) = if let Some(ring) = self.rings.get(&i) {
                let labels = &ring.sites;
                let extra = self
                    .suffix
                    .iter()
                    .find(|(site, _)| *site == i)
                    .map(|(_, k)| *k);
                let mut sites = labels.clone();
                sites.extend(extra);
                let ids = if ring.prefix == "benzena" {
                    g.benzene(&sites)?
                } else {
                    g.saturated_ring(
                        ring_size(&ring.prefix).ok_or_else(|| invalid("unknown carbon ring"))?,
                        &sites,
                    )?
                };
                if let Some(k) = extra {
                    let (c, oxo) = g.carbonyl_pair();
                    let o = g.add(8, 0);
                    g.join(ids[k - 1], c, BondKind::Single);
                    g.join(c, o, BondKind::Single);
                    match self.term {
                        Term::Phenyl => {
                            let a = g.benzene(&[1])?[0];
                            g.join(o, a, BondKind::Single);
                        }
                        Term::Diester => {
                            g.atoms[o].implicit_hydrogens = 1;
                            ports.push((
                                g.atoms[c].id.clone(),
                                g.atoms[oxo].id.clone(),
                                g.atoms[o].id.clone(),
                            ));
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
        Ok((graph, ports))
    }
}

// P26.4.3.1. Both the suffix and its alcohol refer to the same
// primary superatom and superscript local atom.
fn read_composite(text: &str) -> Result<((usize, usize), bool), NamingFailure> {
    let (a, b) = text.split_at(text.bytes().take_while(u8::is_ascii_digit).count());
    let i = a
        .parse::<usize>()
        .map_err(|_| invalid("invalid superatom locant"))?;
    let k = orthography::parse_superscript_number(b)
        .map_err(|m| invalid(&m))?
        .ok_or_else(|| invalid("missing local locant"))?;
    Ok((
        (i, k),
        ordinary_locant_spelling(a, i) && b == orthography::superscript_number(k),
    ))
}

// Only convert external composite labels. Keep the local locants
// inside each organyl untouched for the common ester grammar.
fn mapped_head(
    head: &str,
    suffix: &[(usize, usize)],
    syntax: &mut bool,
) -> Result<String, NamingFailure> {
    let mut words = Vec::new();
    for part in head.split(' ') {
        if part.starts_with(|c: char| c.is_ascii_digit()) {
            let (label, word) = part
                .split_once('-')
                .ok_or_else(|| invalid("missing phane terminal separator"))?;
            let (pos, qualified) = read_composite(label)?;
            if !suffix.contains(&pos) {
                return Err(invalid("terminal does not identify an ester suffix"));
            }
            *syntax &= qualified;
            words.push(format!("{}-{word}", pos.0));
        } else {
            words.push(part.to_owned());
        }
    }
    Ok(words.join(" "))
}

pub(crate) fn analyze_source(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    if !name.contains("phane-") || !name.ends_with("carboxylate") {
        return Ok(None);
    }
    let Some((head, body)) = name.rsplit_once(' ') else {
        return Ok(None);
    };
    let (term, count) = if head == "phenyl" {
        (Term::Phenyl, 1)
    } else {
        (Term::Diester, 2)
    };
    let mut syntax = true;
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
    let mut rings = BTreeMap::new();
    for amp in &hydride.amplificants {
        if ring_size(&amp.prefix).is_none() {
            return Ok(None);
        }
        for (&i, a) in amp.superatoms.iter().zip(&amp.attachments) {
            if !(1..=length).contains(&i)
                || a.len() != if i == 1 || i == length { 1 } else { 2 }
                || rings
                    .insert(
                        i,
                        Ring {
                            prefix: amp.prefix.clone(),
                            sites: a.clone(),
                        },
                    )
                    .is_some()
            {
                return Err(invalid("inconsistent ring attachment positions"));
            }
        }
    }
    if !eligible(length, rings.len()) {
        return Ok(None);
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
        let ((i, k), canonical) = read_composite(w)?;
        if i != 1 && i != length || suffix.iter().any(|(n, _)| *n == i) {
            return Err(invalid("invalid terminal composite ester locant"));
        }
        syntax &= canonical;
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
    let (reference, ports) = written.build()?;
    let mut general = false;
    let mut explicit = false;
    let graph = if written.term == Term::Diester {
        let head = mapped_head(head, &written.suffix, &mut syntax)?;
        let Some(allocation) = super::super::carboxylic_polyester::allocate_organyls(
            &head,
            &reference,
            &ports,
            &[1, length],
        )?
        else {
            return Ok(None);
        };
        explicit = allocation.explicit;
        syntax &= allocation.syntax && (!explicit || allocation.all_explicit);
        general = allocation.general;
        allocation.graph
    } else {
        reference
    };
    let Some(plan) = plan_phane_ester(&graph)? else {
        return Err(failure("unresolved phane ester topology"));
    };
    if let Some(pair) = &plan.terminals {
        syntax &= explicit == (!pair.identical && !plan.parent.symmetric_acid());
    }
    syntax &= written == plan.parent
        && written.hydride().render().map_err(|m| invalid(&m))? == parent
        && hydride.render().map_err(|m| invalid(&m))? == parent;
    let selected = plan.render(NameKind::Preferred);
    Ok(Some(OwnerSource {
        family: EsterOwnerFamily::Phane,
        graph,
        construction: Some(EsterOwnerConstruction::Phane(plan)),
        designation: (syntax && selected.is_ok()).then_some(if general {
            D::GeneralSystematic
        } else {
            D::Preferred
        }),
        selected,
        section: SECTION,
    }))
}
