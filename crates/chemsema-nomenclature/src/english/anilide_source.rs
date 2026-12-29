//! P-66.1.1.3.4 (V3 p.642): a differentiated phenyl ring belongs
//! to the amide N, not to the carbon parent of the amide.
use super::*;
use crate::english::amine_parser::AmineNSubstituentAst as Child;
use crate::english::{halogen, preferred};
#[derive(PartialOrd, Ord, PartialEq, Eq, Clone, Copy)]
enum Site {
    Nitrogen,
    Carbon(usize, bool),
}
fn site(word: &str, qualified: &mut bool) -> Result<Site, NamingFailure> {
    if word == "N" {
        return Ok(Site::Nitrogen);
    }
    let digits = word.trim_end_matches(['′', '\'']);
    let n = digits
        .parse::<usize>()
        .map_err(|_| invalid("invalid anilide locant"))?;
    let marks = &word[digits.len()..];
    if n == 0 || marks.chars().count() > 1 {
        return Err(invalid(
            "anilide locant does not identify one ring or parent site",
        ));
    }
    *qualified &= digits == n.to_string() && marks != "'";
    Ok(Site::Carbon(n, !marks.is_empty()))
}
fn substitution(word: &str, locant: usize) -> Option<OrganicPrefixAst> {
    if let Some((atomic_number, _)) = halogen::carbon_halogen_prefixes().find(|(_, p)| *p == word) {
        return Some(OrganicPrefixAst::Halogen {
            locant,
            atomic_number,
        });
    }
    let carbons = parse_alkane_root(word.strip_suffix("yl")?)?;
    let unit = MononuclearSubstituentAst::Hydrocarbyl {
        carbons,
        attachment_locant: 1,
        parent_multiple_bonds: vec![],
        order: crate::graph::FreeValenceOrderV1::Single,
        prefixes: vec![],
    };
    Some(OrganicPrefixAst::CarbonChild {
        locant,
        unit: Box::new(unit),
        citation_word: word.into(),
    })
}
pub(super) fn parse(stem: &str) -> Result<Option<OrganicNameAst>, NamingFailure> {
    // Strip the suffix at a grammar boundary. This preserves -an- in
    // hexanamide -> hexananilide, as well as form-, acet- and benz-.
    let (head, base) = if let Some(pair) = ["form", "acet", "benz"]
        .into_iter()
        .find_map(|b| stem.strip_suffix(b).map(|h| (h, b)))
    {
        pair
    } else if let Some(chain) = stem.strip_suffix("an") {
        let Some((i, _)) = chain
            .char_indices()
            .find(|(i, _)| parse_alkane_root(&chain[*i..]).is_some())
        else {
            return Ok(None);
        };
        (&stem[..i], &stem[i..])
    } else {
        return Ok(None);
    };
    let Some(mut ast) = parse_organic_ast_with_suffix_sites(
        &format!("{base}amide"),
        None,
        0,
        OrganicParentContext::Neutral,
    )?
    else {
        return Ok(None);
    };
    if !matches!(
        ast.principal,
        OrganicPrincipalAst::Amide { count: 1 } | OrganicPrincipalAst::ExternalAmide { .. }
    ) {
        return Ok(None);
    }
    if !ast.nitrogen_children.is_empty() {
        return Ok(None);
    }
    apply_sites(head, &mut ast, false)?;
    Ok(Some(ast))
}

// P-65.1.6.2: the same primed phenyl ring and N substitution
// apply to the amide end of a retained diacid. No unprimed
// modifications are admitted by this bounded source operation.
fn apply_sites(head: &str, ast: &mut OrganicNameAst, acid: bool) -> Result<(), NamingFailure> {
    let mut child = vec![];
    let mut qualified = true;
    let mut previous = None;
    let mut ring_order = Vec::new();
    let mut tokens = head.split('-');
    while let Some(labels) = tokens.next() {
        if labels.is_empty() && head.is_empty() {
            break;
        }
        let Some(component) = tokens.next() else {
            return Err(unsupported("unsupported anilide modifier"));
        };
        let sites = labels
            .split(',')
            .map(|w| site(w, &mut qualified))
            .collect::<Result<Vec<_>, _>>()?;
        let term = crate::english::alkane::prefix_multiplier(sites.len(), false)
            .ok_or_else(|| unsupported("anilide prefix multiplicity"))?;
        let word = component
            .strip_prefix(&term)
            .ok_or_else(|| invalid("anilide prefix multiplier disagrees with written sites"))?;
        qualified &= sites.windows(2).all(|p| p[0] <= p[1])
            && previous.is_none_or(|last| {
                preferred::compare_iupac_alphanumerical_names(last, word).is_lt()
            });
        previous = Some(word);
        for site in sites {
            match site {
                Site::Nitrogen => {
                    let Some(carbons) = word.strip_suffix("yl").and_then(parse_alkane_root) else {
                        return Err(unsupported("unsupported anilide modifier"));
                    };
                    ast.nitrogen_children.push(Child::Alkyl { carbons });
                }
                Site::Carbon(i, primed) => {
                    let Some(prefix) = (if primed && word == "nitro" {
                        Some(OrganicPrefixAst::Nitro { locant: i })
                    } else {
                        substitution(word, i)
                    }) else {
                        return Err(unsupported("unsupported anilide modifier"));
                    };
                    if primed {
                        if !(2..=6).contains(&i) {
                            return Err(invalid(
                                "anilide phenyl substitution requires position 2 to 6",
                            ));
                        }
                        child.push(prefix);
                        ring_order.push((word, i));
                    } else {
                        if acid || i > ast.carbons || i == 1 {
                            return Err(invalid("anilide amide parent position is unavailable"));
                        }
                        ast.prefixes.push(prefix);
                    }
                }
            }
        }
    }
    // P-14.4: the N attachment fixes position 1. Compare the whole
    // locant set in both directions before comparing in citation order.
    let key = |reverse: bool| {
        let mut cited = ring_order
            .iter()
            .map(|(w, i)| (*w, if reverse { 8 - *i } else { *i }))
            .collect::<Vec<_>>();
        cited.sort_by(|a, b| {
            preferred::compare_iupac_alphanumerical_names(a.0, b.0).then(a.1.cmp(&b.1))
        });
        let mut all = cited.iter().map(|p| p.1).collect::<Vec<_>>();
        all.sort_unstable();
        (all, cited)
    };
    qualified &= key(false) <= key(true);
    ast.nitrogen_children.push(if child.is_empty() {
        Child::Phenyl
    } else {
        Child::CarbonRing {
            carbons: 6,
            aromatic: true, parent_multiple_bonds:vec![],
            prefixes: child,
        }
    });
    ast.general_form = true;
    ast.unqualified_syntax |= !qualified;
    Ok(())
}

// P-65.1.6.1-.2/P-66.1.1.3.3: use only the retained diacid
// lexicon. The terminal amide carbon remains in the acid chain.
pub(super) fn modified_diacid(name: &str) -> Result<Option<OrganicNameAst>, NamingFailure> {
    let aldehyde = name.strip_suffix("aldehydic acid");
    let (stem, anilic) = if let Some(s) = aldehyde {
        (s, false)
    } else if let Some(s) = name.strip_suffix("anilic acid") {
        (s, true)
    } else if let Some(s) = name.strip_suffix("amic acid") {
        (s, false)
    } else {
        return Ok(None);
    };
    let Some((head, carbons, ring_site)) = RETAINED_DIACID_PARENTS
        .iter()
        .find_map(|(parent, n, _)| {
            let root = parent.strip_suffix("ic acid")?;
            Some((stem.strip_suffix(root)?, *n, None))
        })
        .or_else(|| {
            [("terephthal", 4), ("isophthal", 3), ("phthal", 2)]
                .into_iter()
                .find_map(|(root, site)| Some((stem.strip_suffix(root)?, 6, Some(site))))
        })
    else {
        return Ok(None);
    };
    // oxamic acid has a separate contracted retained parent.
    if carbons == 2 && !anilic && aldehyde.is_none() {
        return Err(invalid(
            "oxalamic acid requires the contracted oxamic parent",
        ));
    }
    let mut ast = OrganicNameAst {
        carbonyl_spelling: None,
        source_method: OrganicSourceMethod::Substitutive,
        family: ParentFamily::SaturatedCarbonChain,
        carbons,
        parent_multiple_bonds: vec![],
        principal: OrganicPrincipalAst::Acid,
        prefixes: vec![],
        nitrogen_children: vec![],
        general_form: true,
        unqualified_syntax: false,
    };
    // P-65.1.6.3: only the retained diacid root licenses this
    // suffix. The formyl carbon is external to a benzene ring, but
    // part of the numbered chain when it replaces the terminal COOH.
    if aldehyde.is_some() {
        if !head.is_empty() {
            return Ok(None);
        }
        if let Some(locant) = ring_site {
            ast.family = ParentFamily::BenzoicParent;
            let Some(source) =
                super::super::functional_acyl::parse_functional_acyl_structure("formyl")?
            else {
                return Ok(None);
            };
            ast.prefixes.push(OrganicPrefixAst::Acyl {
                locant,
                source: Box::new(source),
                citation_word: "formyl".into(),
            });
        } else {
            ast.prefixes.push(OrganicPrefixAst::Oxo { locant: carbons });
        }
        return Ok(Some(ast));
    }
    let children = if anilic {
        apply_sites(head, &mut ast, true)?;
        std::mem::take(&mut ast.nitrogen_children)
    } else {
        let units = super::super::amine_parser::n_units(head)?;
        if !units.tail.is_empty() || !units.carbon_prefixes.is_empty() {
            return Ok(None);
        }
        ast.unqualified_syntax |= !units.syntax_qualified
            || !units
                .citation_words
                .windows(2)
                .all(|w| preferred::compare_iupac_alphanumerical_names(&w[0], &w[1]).is_lt());
        units.nodes
    };
    if children.len() > 2 {
        return Err(invalid(
            "terminal amide nitrogen has at most two substituents",
        ));
    }
    if let Some(locant) = ring_site {
        ast.family = ParentFamily::BenzoicParent;
        ast.prefixes.push(OrganicPrefixAst::Carbamoyl {
            locant,
            children,
            citation_word: "carbamoyl".into(),
        });
        return Ok(Some(ast));
    }
    ast.prefixes.push(if children.is_empty() {
        OrganicPrefixAst::Amino { locant: carbons }
    } else {
        OrganicPrefixAst::SubstitutedAmino {
            locant: carbons,
            children,
            citation_word: if anilic { "anilino" } else { "amino" }.into(),
        }
    });
    ast.prefixes.push(OrganicPrefixAst::Oxo { locant: carbons });
    Ok(Some(ast))
}
