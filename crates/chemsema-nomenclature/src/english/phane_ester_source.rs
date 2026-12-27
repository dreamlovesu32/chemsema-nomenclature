//! P26 phane locants bind expanded atoms, not string examples.
use super::super::ester_assembly::Builder;
use super::*;
impl Parent {
    fn build(&self) -> Result<ChemicalGraphV1, NamingFailure> {
        plan::check_mapped_atom_budget(
            self.length
                + 5 * self.rings.len()
                + self.oxo.len()
                + match self.term {
                    Term::Phenyl => 9,
                    Term::Alkyl([a, b]) => a + b + 6,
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
                        Term::Alkyl(sizes) => {
                            let n = sizes[usize::from(i != 1)];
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

#[derive(Clone, Copy)]
struct WrittenEnd<'a> {
    word: &'a str,
    size: usize,
    label: Option<(usize, usize)>,
    canonical: bool,
}
fn read_end(text: &str) -> Result<Option<WrittenEnd<'_>>, NamingFailure> {
    let (label, word, canonical) = if let Some((ls, w)) = text.split_once('-') {
        let (label, canonical) = read_composite(ls)?;
        (Some(label), w, canonical)
    } else {
        (None, text, true)
    };
    let Some(size) = word.strip_suffix("yl").and_then(alkane::parse_alkane_root) else {
        return Ok(None);
    };
    Ok(Some(WrittenEnd {
        word,
        size,
        label,
        canonical,
    }))
}

pub(crate) fn analyze_source(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    if !name.contains("benzen") || !name.contains("phane-") || !name.ends_with("carboxylate") {
        return Ok(None);
    }
    let Some((head, body)) = name.rsplit_once(' ') else {
        return Ok(None);
    };
    let mut pending = None;
    let (term, count, mut syntax) = if head == "phenyl" {
        (Term::Phenyl, 1, true)
    } else if let Some((left, right)) = head.split_once(' ') {
        let Some(a) = read_end(left)? else {
            return Ok(None);
        };
        let Some(b) = read_end(right)? else {
            return Ok(None);
        };
        pending = Some([a, b]);
        (
            Term::Alkyl([a.size, b.size]),
            2,
            a.canonical
                && b.canonical
                && a.size != b.size
                && pref::compare_iupac_alphanumerical_names(a.word, b.word).is_lt(),
        )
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
            Term::Alkyl([n, n]),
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
    let mut written = Parent {
        length,
        rings,
        oxa,
        oxo,
        suffix,
        term,
    };
    if let Some(ends) = pending {
        // Bind to written composite suffix locants before selecting the
        // parent. Supplying one position fixes the other by exclusion.
        let mut slots = [None; 2];
        let mut sizes = [0; 2];
        for (j, end) in ends.iter().enumerate() {
            if let Some(pos) = end.label {
                if !written.suffix.contains(&pos) {
                    return Err(invalid("terminal does not identify an ester suffix"));
                }
                slots[j] = Some(usize::from(pos.0 != 1));
            }
        }
        let first = match slots {
            [Some(a), Some(b)] if a == b => {
                return Err(invalid("duplicate phane alcohol position"))
            }
            [Some(a), _] => a,
            [None, Some(b)] => 1 - b,
            [None, None] => 0,
        };
        sizes[first] = ends[0].size;
        sizes[1 - first] = ends[1].size;
        written.term = Term::Alkyl(sizes);
    }
    let graph = written.build()?;
    let Some(plan) = plan_phane_ester(&graph)? else {
        return Err(failure("unresolved phane ester topology"));
    };
    if let Some(ends) = pending {
        let required = ends[0].size != ends[1].size && !plan.parent.symmetric_acid();
        if required && ends.iter().all(|x| x.label.is_none()) {
            return Err(NamingFailure::Ambiguous {
                message:
                    "different alcohols on inequivalent phane ester sites need composite locants"
                        .into(),
            });
        }
        syntax &= ends.iter().all(|x| x.label.is_some() == required);
        // Equivalent parent ends can be exchanged without changing
        // the supplied structure. Retain the actual graph above.
        if !required {
            written.term = plan.parent.term.clone();
        }
    }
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
