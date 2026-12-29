//! P-101.2.6 and Table 10.1 (V3 pp.957–959,1136), P-65.6.3.3.6
//! (p.622). Numbered 5α-cholestane, with two independent 3,6 faces.
//! No acid atoms or acid names are part of the stereoparent template.
use super::alcohol_polyester::{
    anion, bind_anions, multiplied_anion, AlcoholPositions, WrittenAlcohol,
};
use super::ester_assembly::{Builder, EsterComponents};
use super::*;
use crate::english::functional_acyl::plan_acyl_substituent_with_status;
const SECTION: &str = "P-65.6.3.3.6/P-101.2.6";
#[derive(Clone, Copy)]
struct Faces {
    three: char,
    six: char,
}
impl Faces {
    fn diol(self) -> Result<(ChemicalGraphV1, [String; 2]), NamingFailure> {
        let mut b = Builder::default();
        // Locants 1–27 in the printed projection. Internal slots 28,29
        // are the two oxygen attachments, not steroid locants.
        for i in 1..=29 {
            b.add(if i <= 27 { 6 } else { 8 }, if i <= 27 { 4 } else { 2 });
        }
        let edges = (1..10)
            .chain(11..17)
            .chain(22..25)
            .map(|a| (a, a + 1))
            .chain([
                (10, 1),
                (5, 10),
                (9, 11),
                (8, 14),
                (13, 17),
                (13, 18),
                (10, 19),
                (17, 20),
                (20, 21),
                (20, 22),
                (25, 26),
                (25, 27),
                (3, 28),
                (6, 29),
            ]);
        for (a, c) in edges {
            b.join(a - 1, c - 1, BondKind::Single);
            b.atoms[a - 1].implicit_hydrogens -= 1;
            b.atoms[c - 1].implicit_hydrogens -= 1;
        }
        let mut g = b.finish()?;
        let id = |i: usize| g.atoms[i - 1].id.clone();
        // Oriented tuples follow the wedges of p.622. Zero denotes H.
        for (n, refs, cw) in [
            (3, [2, 4, 28, 0], self.three == 'β'),
            (5, [6, 10, 4, 0], false),
            (6, [7, 5, 29, 0], self.six == 'α'),
            (8, [9, 7, 14, 0], true),
            (9, [11, 8, 10, 0], true),
            (10, [5, 1, 19, 9], true),
            (13, [14, 12, 18, 17], true),
            (14, [15, 13, 8, 0], false),
            (17, [20, 16, 13, 0], true),
            (20, [21, 22, 17, 0], false),
        ] {
            g.stereo.push(StereoElementV1::Tetrahedral {
                id: format!("chol-{n}"),
                center: id(n),
                references: refs.map(|r| {
                    if r == 0 {
                        StereoReferenceV1::ImplicitHydrogen
                    } else {
                        StereoReferenceV1::Atom(id(r))
                    }
                }),
                parity: if cw {
                    TetrahedralParityV1::Clockwise
                } else {
                    TetrahedralParityV1::Anticlockwise
                },
            });
        }
        let ports = [id(28), id(29)];
        crate::engine::validate_public_graph_semantics(&g)?;
        Ok((g, ports))
    }
    fn word(self) -> String {
        format!("5α-cholestane-3{},6{}", self.three, self.six)
    }
}
pub(crate) fn name(
    g: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<Option<NamingResult>, NamingFailure> {
    if kind == NameKind::Retained
        || g.stereo.len() != 10
        || g.components.len() != 1
        || g.components[0].count != 1
        || g.atoms
            .iter()
            .any(|a| a.isotope.is_some() || a.formal_charge != 0 || a.radical != RadicalState::None)
        || !g
            .free_valence_topology()
            .map_err(|m| invalid(&m))?
            .sites
            .is_empty()
    {
        return Ok(None);
    }
    let facts = crate::chemistry::functional_occurrences(g).map_err(|m| invalid(&m))?;
    let Some(parts) = EsterComponents::from_facts(g, &facts)? else {
        return Ok(None);
    };
    let [a, b] = parts.sites.as_slice() else {
        return Ok(None);
    };
    let i = a.alcohol_component;
    if parts.components.len() != 3
        || i != b.alcohol_component
        || a.acid_component == b.acid_component
        || [a.acid_component, b.acid_component].contains(&i)
        || parts.components[i].len() != 29
    {
        return Ok(None);
    }
    // Only tetrahedra wholly owned by the stereoparent can be transferred.
    let ids = &parts.components[i];
    for descriptor in &g.stereo {
        let StereoElementV1::Tetrahedral {
            center, references, ..
        } = descriptor
        else {
            return Ok(None);
        };
        if !ids.contains(center)
            || !references.iter().all(|r| match r {
                StereoReferenceV1::Atom(a) => ids.contains(a),
                StereoReferenceV1::ImplicitHydrogen => true,
            })
        {
            return Ok(None);
        }
    }
    let base = parts.alcohol_reference(g, i)?;
    let mut matched = None;
    for three in ['α', 'β'] {
        for six in ['α', 'β'] {
            let faces = Faces { three, six };
            let (template, ports) = faces.diol()?;
            if base.is_isomorphic_to(&template).map_err(|m| invalid(&m))? {
                if matched.is_some() {
                    return Err(failure("nonunique stereoparent assignment"));
                }
                let first_at_three =
                    ester_assembly::same_rooted_component(&base, &a.oxygen, &template, &ports[0])?;
                matched = Some((faces, first_at_three));
            }
        }
    }
    let Some((faces, first_at_three)) = matched else {
        return Ok(None);
    };
    let arm = |s: &ester_assembly::EsterCut| {
        plan_acyl_substituent_with_status(g, &s.carbon, &parts.components[s.acid_component])
    };
    let (Some(x), Some(y)) = (arm(a)?, arm(b)?) else {
        return Err(failure("unsupported steroid acid component"));
    };
    if let Some(e) = x.preferred_issue().or(y.preferred_issue()) {
        return Err(e.clone());
    }
    let unit = anion(&x)?;
    let tail = if x
        .fragment()
        .is_isomorphic_to(y.fragment())
        .map_err(|m| invalid(&m))?
    {
        multiplied_anion(&unit.word, unit.substituted, 2)?
    } else {
        let other = anion(&y)?;
        let (l, r) = if first_at_three { (3, 6) } else { (6, 3) };
        let mut words = [(l, unit.word), (r, other.word)];
        let ordering =
            crate::english::preferred::compare_iupac_alphanumerical_names(&words[0].1, &words[1].1);
        if ordering.is_eq() {
            return Err(failure(
                "different steroid acyl groups have tied citation words",
            ));
        }
        if ordering.is_gt() {
            words.reverse();
        }
        words
            .into_iter()
            .map(|(loc, word)| {
                let body = if word.starts_with(|c: char| c.is_ascii_digit()) {
                    enclose(&word)
                } else {
                    word
                };
                format!("{loc}-{body}")
            })
            .collect::<Vec<_>>()
            .join(" ")
    };
    let suffix = if kind == NameKind::Preferred {
        "diyl"
    } else {
        "diol"
    };
    let mut n = result(format!("{}-{suffix} {tail}", faces.word()), kind, SECTION);
    n.decisions.push(trace(
        SECTION,
        &format!(
            "mapped 5α stereoparent and two mapped acyl components at oxygen atoms {} and {}",
            a.oxygen, b.oxygen
        ),
    ));
    Ok(Some(n))
}
pub(in crate::english) fn read(text: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    let Some(rest) = text.strip_prefix("5α-cholestane-3") else {
        return Ok(None);
    };
    let Some((locants, tail)) = rest.split_once('-') else {
        return Ok(None);
    };
    let Some((a, b)) = locants.split_once(",6") else {
        return Ok(None);
    };
    if !matches!(a, "α" | "β") || !matches!(b, "α" | "β") {
        return Ok(None);
    }
    let faces = Faces {
        three: a.chars().next().unwrap(),
        six: b.chars().next().unwrap(),
    };
    let Some((suffix, word)) = tail.split_once(' ') else {
        return Ok(None);
    };
    if !matches!(suffix, "diol" | "diyl") {
        return Ok(None);
    }
    let (base, ports) = faces.diol()?;
    let alcohol = WrittenAlcohol {
        positions: AlcoholPositions::Parent,
        numbering: base.atoms.iter().take(27).map(|a| a.id.clone()).collect(),
        sites: vec![
            (base.atoms[2].id.clone(), ports[0].clone()),
            (base.atoms[5].id.clone(), ports[1].clone()),
        ],
        graph: base,
        qualified: true,
    };
    let words = top_words(word)?;
    let Some(bound) = bind_anions(&alcohol, &words)? else {
        return Ok(None);
    };
    let graph = bound.graph;
    if graph.stereo.len() != 10 {
        return Err(failure("steroid acid stereodescriptors are not mapped"));
    }
    let valid = bound.syntax
        && if bound.groups == 1 {
            !bound.explicit
        } else {
            bound.all_explicit
        };
    let selected = name(&graph, NameKind::Preferred)
        .and_then(|n| n.ok_or_else(|| failure("steroid ester selection is unavailable")));
    let selected = match selected {
        Err(e @ (NamingFailure::Unsupported { .. } | NamingFailure::Unresolved { .. })) => Err(e),
        Err(e) => return Err(e),
        Ok(n) => Ok(n),
    };
    let designation = if valid {
        if suffix == "diol" || bound.general {
            Some(D::GeneralSystematic)
        } else if selected.is_ok() {
            Some(D::Preferred)
        } else {
            None
        }
    } else {
        None
    };
    Ok(Some(OwnerSource {
        family: EsterOwnerFamily::Steroid,
        graph,
        designation,
        construction: None,
        selected,
        section: SECTION,
    }))
}
