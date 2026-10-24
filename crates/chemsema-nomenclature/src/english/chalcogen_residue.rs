//! P-63.2.2 rooted carrier attachments shared by mapped principal families.
use super::*;
use crate::graph::IndexedGraph;

pub(super) fn render(
    g: &ChemicalGraphV1,
    carrier: &str,
    root: &str,
) -> Result<String, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(g)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let c = g
        .atoms
        .iter()
        .position(|a| a.id == carrier)
        .ok_or_else(|| unsupported("missing chalcogen carrier"))?;
    let r = g
        .atoms
        .iter()
        .position(|a| a.id == root)
        .ok_or_else(|| unsupported("missing rooted carbon"))?;
    // P-29/P-46: use the existing actual-attachment carbon residue algorithm.
    let name = super::super::alkane::name_hydrocarbon_substituent(r, c, &indexed)
        .ok_or_else(|| unsupported("rooted chalcogen carbon residue unresolved"))?;
    let word = if name.complex {
        format!("({})", name.rendered)
    } else {
        name.rendered
    };
    // P-63.2.2.1.1/.2: oxygen concatenation versus substituted sulfanyl.
    let suffix = match g.atoms[c].atomic_number {
        8 => "oxy",
        16 => "sulfanyl",
        34 => "selanyl",
        52 => "tellanyl",
        _ => return Err(unsupported("chalcogen carrier element")),
    };
    if g.atoms[c].atomic_number == 8 {
        // P-63.2.2.2: this retained contracted prefix is simple and
        // unsubstitutable; its rooted graph was already validated as tert-butyl.
        if word == "tert-butyl" {
            return Ok("tert-butoxy".into());
        }
        for (alkyl, contracted) in [
            ("methyl", "methoxy"),
            ("ethyl", "ethoxy"),
            ("propyl", "propoxy"),
            ("butyl", "butoxy"),
        ] {
            if word == alkyl {
                return Ok(contracted.into());
            }
        }
    }
    Ok(format!("{word}{suffix}"))
}

pub(super) fn attachments(
    g: &ChemicalGraphV1,
    anchor: &str,
    excluded: &BTreeSet<String>,
) -> Result<Option<Vec<SubstituentAttachment>>, NamingFailure> {
    let mut mother = BTreeSet::new();
    let mut todo = vec![anchor.to_owned()];
    while let Some(id) = todo.pop() {
        if !mother.insert(id.clone()) {
            continue;
        }
        for (next, _) in neighbors(g, &id) {
            if g.atoms.iter().any(|a| a.id == next && a.atomic_number == 6) {
                todo.push(next.into());
            }
        }
    }
    let mut result = Vec::new();
    let mut used = BTreeSet::new();
    for c in &g.atoms {
        if excluded.contains(&c.id) {
            continue;
        }
        if !matches!(c.atomic_number, 8 | 16 | 34 | 52)
            || c.formal_charge != 0
            || c.implicit_hydrogens != 0
        {
            continue;
        }
        let ns = neighbors(g, &c.id);
        if ns.len() != 2
            || ns.iter().any(|(id, k)| {
                *k != BondKind::Single
                    || !g.atoms.iter().any(|a| a.id == *id && a.atomic_number == 6)
            })
        {
            continue;
        }
        let inner = ns
            .iter()
            .filter(|(id, _)| mother.contains(*id))
            .collect::<Vec<_>>();
        if inner.is_empty() {
            continue;
        }
        if inner.len() != 1 {
            return Ok(None);
        }
        let parent = inner[0].0;
        let root = ns.iter().find(|(id, _)| *id != parent).unwrap().0;
        let mut atoms = BTreeSet::new();
        let mut pending = vec![root.to_owned()];
        while let Some(id) = pending.pop() {
            if !atoms.insert(id.clone()) {
                continue;
            }
            if mother.contains(&id) || !g.atoms.iter().any(|a| a.id == id && a.atomic_number == 6) {
                return Ok(None);
            }
            for (next, _) in neighbors(g, &id) {
                if next != c.id {
                    pending.push(next.to_owned());
                }
            }
        }
        // P-29.3.2/P-46: this carbon-child algorithm is acyclic. A ring
        // must reach its own parent-family algorithm, not lose a closure edge.
        let edges = g
            .bonds
            .iter()
            .filter(|b| atoms.contains(&b.atoms[0]) && atoms.contains(&b.atoms[1]))
            .count();
        if edges + 1 != atoms.len() {
            return Ok(None);
        }
        // Algorithm resource boundary, not a normative carbon-count rule.
        if atoms.len() > 20 || atoms.iter().any(|a| used.contains(a)) {
            return Ok(None);
        }
        match render(g, &c.id, root) {
            Ok(_) => (),
            Err(NamingFailure::Unsupported { .. }) => return Ok(None),
            Err(error) => return Err(error),
        }
        used.extend(atoms.iter().cloned());
        result.push(SubstituentAttachment {
            parent_atom: parent.to_owned(),
            attachment_atom: c.id.clone(),
            structure: SubstituentStructure::ChalcogenEther {
                chalcogen: c.id.clone(),
                root: root.into(),
                atoms: atoms.into_iter().collect(),
            },
        });
    }
    Ok(Some(result))
}

pub(crate) struct ParsedToken<'a> {
    pub tail: &'a str,
    pub citation_word: &'a str,
    pub count: usize,
    pub atomic_number: u8,
    pub parent: super::super::EnglishHydrocarbonNameAst,
    pub attachment: usize,
    pub qualified: bool,
}

// P-16.5.1/.2/.4: scan actual nested units; a hyphen inside a child is not a
// separator between prefixes of the mother. No naming renderer is consulted.
fn enclosed(text: &str) -> Result<Option<(&str, &str, char)>, NamingFailure> {
    let Some(first) = text.chars().next().filter(|c| matches!(c, '(' | '[' | '{')) else {
        return Ok(None);
    };
    let mut stack = Vec::new();
    for (i, c) in text.char_indices() {
        match c {
            '(' => stack.push(')'),
            '[' => stack.push(']'),
            '{' => stack.push('}'),
            ')' | ']' | '}' => {
                if stack.pop() != Some(c) {
                    return Err(NamingFailure::InvalidInput {
                        message: "mismatched chalcogen prefix enclosure".into(),
                    });
                }
                if stack.is_empty() {
                    return Ok(Some((&text[1..i], &text[i + 1..], first)));
                }
            }
            _ => (),
        }
    }
    Err(NamingFailure::InvalidInput {
        message: "unterminated chalcogen prefix enclosure".into(),
    })
}

pub(crate) fn parse_token(word: &str) -> Result<Option<ParsedToken<'_>>, NamingFailure> {
    // P-63.2.2.2: simple retained tert-butoxy carries the same real
    // branched child as tert-butyl, without a compound outer enclosure.
    for n in 1..=20 {
        let token = format!("{}tert-butoxy", super::super::alkane::MULTIPLIERS[n]);
        if let Some(tail) = word.strip_prefix(&token) {
            let (parent, attachment) =
                super::super::parser::carbon_attachment_ast("tert-butyl")?.unwrap();
            return Ok(Some(ParsedToken {
                tail,
                citation_word: "tert-butoxy",
                count: n,
                atomic_number: 8,
                parent,
                attachment,
                qualified: true,
            }));
        }
    }
    let mut count = 1;
    let mut body = word;
    for n in 2..=20 {
        if let Some(tail) = word.strip_prefix(super::super::alkane::COMPLEX_MULTIPLIERS[n]) {
            count = n;
            body = tail;
            break;
        }
    }
    let Some((unit, tail, outer)) = enclosed(body)? else {
        return Ok(None);
    };
    let Some((residue, z)) = [
        ("sulfanyl", 16),
        ("selanyl", 34),
        ("tellanyl", 52),
        ("oxy", 8),
    ]
    .into_iter()
    .find_map(|(suffix, z)| unit.strip_suffix(suffix).map(|r| (r, z))) else {
        return Ok(None);
    };
    let (residue, inner) = if let Some((r, t, _)) = enclosed(residue)? {
        if !t.is_empty() {
            return Ok(None);
        }
        (r, true)
    } else {
        (residue, false)
    };
    let Some((parent, attachment)) = super::super::parser::carbon_attachment_ast(residue)? else {
        return Ok(None);
    };
    // P-16/P-63.2.2: inner locanted carbon groups are enclosed; the
    // compound outer enclosure advances when the inner parentheses exist.
    let expected = if inner { '[' } else { '(' };
    // P-29.2/P-46.1.2/.8/.9: a legal General mother cannot confer
    // chain/numbering eligibility on its child. Interpretation is preserved
    // even when this independent structural qualification is unavailable.
    let child_qualified =
        super::super::alkane::carbon_attachment_source_qualified(&parent, attachment);
    let forbidden_mono_locant = matches!(
        parent.parent,
        super::super::EnglishHydrocarbonParentAst::Acyclic { carbons: 1 }
    ) && residue.ends_with("-1-yl");
    let qualified = outer == expected
        && (inner || !residue.contains('-') || residue == "tert-butyl")
        && child_qualified
        && !forbidden_mono_locant;
    Ok(Some(ParsedToken {
        tail,
        citation_word: unit,
        count,
        atomic_number: z,
        parent,
        attachment,
        qualified,
    }))
}
