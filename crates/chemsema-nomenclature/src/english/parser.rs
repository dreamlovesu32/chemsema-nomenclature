use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    GraphAssumptionV1, RadicalState,
};
use crate::{NamingFailure, RuleDecision};

use super::alkane::{MULTIPLIERS, parse_alkane_root};
use super::cyclic::name_hydrocarbon;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BondLocantAst {
    pub lower: usize,
    pub higher: Option<usize>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum EnglishHydrocarbonParentAst {
    Acyclic { carbons: usize },
    Monocycle { carbons: usize },
    Bicyclo { bridges: [usize; 3] },
    Spiro { rings: [usize; 2] },
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EnglishHydrocarbonNameAst {
    pub parent: EnglishHydrocarbonParentAst,
    pub double_bonds: Vec<BondLocantAst>,
    pub triple_bonds: Vec<BondLocantAst>,
    pub substituents: Vec<SimpleAlkylSubstituentAst>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SimpleAlkylSubstituentAst {
    pub locant: usize,
    pub carbons: usize,
    pub attachment: usize,
    pub double_bonds: Vec<BondLocantAst>,
    pub triple_bonds: Vec<BondLocantAst>,
}

// P-29.2/P-31/P-46: interpret the written carbon parent and free-valence
// position independently; an embedded parent need not be its standalone PIN.
pub(crate) fn carbon_attachment_ast(
    word: &str,
) -> Result<Option<(EnglishHydrocarbonNameAst, usize)>, NamingFailure> {
    // P-63.2.2.2/P-57.1.2: retain the actual branched tert-butyl parent,
    // never interpret its four-carbon formula as an unbranched butyl group.
    let (parent, site) = if word == "tert-butyl" {
        ("2-methylpropane".to_owned(), 2)
    } else if word == "ethenyl" {
        ("ethene".to_owned(), 1)
    } else if word == "ethynyl" {
        ("ethyne".to_owned(), 1)
    } else if let Some(stem) = word.strip_suffix("-yl") {
        let Some((body, number)) = stem.rsplit_once('-') else {
            return Ok(None);
        };
        let site = number
            .parse::<usize>()
            .map_err(|_| invalid("invalid carbon attachment locant"))?;
        (format!("{body}e"), site)
    } else if let Some(root) = word.strip_suffix("yl") {
        let Some(n) = parse_alkane_root_exact(root) else {
            return Ok(None);
        };
        (format!("{}ane", super::alkane::alkane_root(n).unwrap()), 1)
    } else {
        return Ok(None);
    };
    let ast = parse_hydrocarbon_ast(&parent)?;
    let EnglishHydrocarbonParentAst::Acyclic { carbons } = ast.parent else {
        return Ok(None);
    };
    if site == 0 || site > carbons {
        return Err(invalid("carbon attachment outside parent"));
    }
    if carbons + ast.substituents.iter().map(|s| s.carbons).sum::<usize>() > 20 {
        return Err(NamingFailure::Unsupported {
            feature: "rooted chalcogen residue exceeds the current analysis budget".into(),
            rule_area: "P-29/P-46 carbon residue construction".into(),
        });
    }
    Ok(Some((ast, site)))
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EnglishHydrocarbonParseResult {
    pub ast: EnglishHydrocarbonNameAst,
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

/// Interpret the written parent, bonds and children without invoking a namer.
/// `canonical_name` is a compatibility spelling field; preferred selection is
/// available separately through `analyze_hydrocarbon_name`.
pub fn parse_hydrocarbon_name(name: &str) -> Result<EnglishHydrocarbonParseResult, NamingFailure> {
    // P-12.1/.4/P-21/P-22/P-23/P-24/P-31: structural interpretation is
    // independent of the supported graph-to-name domain and PIN spelling.
    let ast = parse_hydrocarbon_ast(name)?;
    let graph = graph_from_ast(&ast)?;
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    crate::engine::validate_public_graph_semantics(&graph)?;
    let parent_section = match ast.parent {
        EnglishHydrocarbonParentAst::Acyclic { .. } => "P-21.2.1",
        EnglishHydrocarbonParentAst::Monocycle { .. } => "P-22.1.1",
        EnglishHydrocarbonParentAst::Bicyclo { .. } => "P-23.2.2",
        EnglishHydrocarbonParentAst::Spiro { .. } => "P-24.2.1",
    };
    let mut decisions = vec![
        crate::english::plan::decision(
            parent_section,
            "constructed the actual written hydrocarbon parent and its attached carbon residues",
        ),
        crate::english::plan::decision(
            "P-12.1",
            "validated the complete interpreted graph independently of optional preferred-name selection",
        ),
    ];
    if !ast.double_bonds.is_empty() || !ast.triple_bonds.is_empty() {
        decisions.push(crate::english::plan::decision("P-31.1.1","bound each written multiple-bond locant to an actual parent edge before name selection"));
    }
    Ok(EnglishHydrocarbonParseResult {
        ast,
        graph,
        canonical_name: name.into(),
        decisions,
    })
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EnglishHydrocarbonNameAnalysis {
    pub parsed: EnglishHydrocarbonParseResult,
    pub preferred: Result<crate::NamingResult, NamingFailure>,
    pub supplied: crate::NameProperties,
}

/// Analyze the supplied spelling and optional preferred output independently
/// after structural interpretation. A failed selection never removes the graph.
pub fn analyze_hydrocarbon_name(
    name: &str,
) -> Result<EnglishHydrocarbonNameAnalysis, NamingFailure> {
    let parsed = parse_hydrocarbon_name(name)?;
    // P-12.1/P-52: use the public method selection, not merely a local
    // hydrocarbon renderer, when analyzing a complete molecule's PIN.
    let preferred = crate::structure_to_name(
        &parsed.graph,
        &crate::NamingOptions {
            language: crate::NamingLanguage::English,
            kind: crate::NameKind::Preferred,
        },
    );
    let designation = preferred
        .as_ref()
        .ok()
        .filter(|n| n.name == name)
        .and_then(|n| n.iupac_designation())
        .or_else(|| {
            source_general_hydrocarbon(name, &parsed.ast)
                .then_some(super::general::NameDesignation::GeneralSystematic)
        });
    let supplied=designation.map_or_else(
        ||crate::NameProperties::unknown(name,"hydrocarbon structure interpreted, but this source spelling has no established general or preferred qualification"),
        |d|crate::NameProperties::known(name,d,Some(matches!(d,super::general::NameDesignation::RetainedPreferred|super::general::NameDesignation::RetainedGeneral)),"P-12.1/P-12.4/P-21/P-22/P-23/P-24/P-31"));
    Ok(EnglishHydrocarbonNameAnalysis {
        parsed,
        preferred,
        supplied,
    })
}

// P-21.2.1/P-22.1.1/P-23.2.2/P-24.2.1/P-31.1.1: these source
// constructions prove General use without consulting a graph naming engine.
// This does not determine their complete-name preferred-method competition.
fn source_general_hydrocarbon(name: &str, ast: &EnglishHydrocarbonNameAst) -> bool {
    if !ast.substituents.is_empty() {
        return false;
    }
    if ast.parent == (EnglishHydrocarbonParentAst::Acyclic { carbons: 2 })
        && ast.double_bonds.is_empty()
        && ast.triple_bonds == [simple_locant(1)]
        && name == "ethyne"
    {
        return true;
    }
    if !ast.double_bonds.is_empty() || !ast.triple_bonds.is_empty() {
        return source_general_unsaturated_parent(name, ast);
    }
    let (leader, carbons) = match ast.parent {
        EnglishHydrocarbonParentAst::Acyclic { carbons } => (String::new(), carbons),
        EnglishHydrocarbonParentAst::Monocycle { carbons } => ("cyclo".into(), carbons),
        EnglishHydrocarbonParentAst::Bicyclo { bridges } => (
            format!("bicyclo[{}.{}.{}]", bridges[0], bridges[1], bridges[2]),
            bridges.iter().sum::<usize>() + 2,
        ),
        EnglishHydrocarbonParentAst::Spiro { rings } => (
            format!("spiro[{}.{}]", rings[0], rings[1]),
            rings.iter().sum::<usize>() + 1,
        ),
    };
    super::alkane::alkane_root(carbons).is_some_and(|root| name == format!("{leader}{root}ane"))
}

// P-14.3.3/.4/P-31.1.1: qualify a complete unsaturated chain or single
// ring from its written bond map, lowest locants and grammar realization.
// No graph-to-name call or retained-name decision participates here.
fn source_general_unsaturated_parent(name: &str, ast: &EnglishHydrocarbonNameAst) -> bool {
    if ast
        .double_bonds
        .iter()
        .chain(&ast.triple_bonds)
        .any(|l| l.higher.is_some())
    {
        return false;
    }
    let (carbons, cyclic) = match ast.parent {
        EnglishHydrocarbonParentAst::Acyclic { carbons } => (carbons, false),
        EnglishHydrocarbonParentAst::Monocycle { carbons } => (carbons, true),
        _ => return false,
    };
    let mut doubles = ast.double_bonds.iter().map(|l| l.lower).collect::<Vec<_>>();
    doubles.sort_unstable();
    let mut triples = ast.triple_bonds.iter().map(|l| l.lower).collect::<Vec<_>>();
    triples.sort_unstable();
    let key = |double: &[usize], triple: &[usize]| {
        let mut all = double.iter().chain(triple).copied().collect::<Vec<_>>();
        all.sort_unstable();
        let mut d = double.to_vec();
        d.sort_unstable();
        (all, d)
    };
    let written = key(&doubles, &triples);
    if cyclic {
        // P-31.1.3.1: all actual ring starting points and both directions
        // give the entire allowed numbering domain for this unsubstituted ring.
        for start in 0..carbons {
            for reverse in [false, true] {
                let map = |l: &usize| {
                    if reverse {
                        (start + carbons - l) % carbons + 1
                    } else {
                        (l - 1 + carbons - start) % carbons + 1
                    }
                };
                if key(
                    &doubles.iter().map(map).collect::<Vec<_>>(),
                    &triples.iter().map(map).collect::<Vec<_>>(),
                ) < written
                {
                    return false;
                }
            }
        }
    } else {
        // P-31.1.1: reflected chain bond locants are n-lower; compare
        // the whole multiple set before giving double bonds preference.
        if key(
            &doubles.iter().map(|l| carbons - l).collect::<Vec<_>>(),
            &triples.iter().map(|l| carbons - l).collect::<Vec<_>>(),
        ) < written
        {
            return false;
        }
    }
    let Some(root) = super::alkane::alkane_root(carbons) else {
        return false;
    };
    let leader = if cyclic { "cyclo" } else { "" };
    if doubles.len() + triples.len() == 1 && (cyclic || carbons <= 3) {
        // P-14.3.4.2(d)/P-31.1.3.1: the source systematic word omits
        // the sole unambiguous bond locant; retained PIN selection is separate.
        return name
            == format!(
                "{leader}{root}{}",
                if triples.is_empty() { "ene" } else { "yne" }
            );
    }
    super::advanced::unsaturation_ending(&format!("{leader}{root}"), &doubles, &triples)
        .is_ok_and(|word| word == name)
}

// P-12.4: compatibility result-property access must not infer General use
// solely from the fallback NameKind after unavailable selected-name analysis.
pub(super) fn systematic_hydrocarbon_designation(
    name: &str,
) -> Option<Option<super::general::NameDesignation>> {
    let parsed = parse_hydrocarbon_name(name).ok()?;
    // P-21.1.1.2/P-21.2.1/P-22.1.2/P-31.1.2.1/P-52.2.1.1:
    // retained identity belongs to this recognized source token, not its kind.
    if matches!(
        name,
        "methane" | "ethane" | "propane" | "butane" | "benzene" | "acetylene"
    ) {
        return Some(Some(super::general::NameDesignation::RetainedPreferred));
    }
    Some(
        source_general_hydrocarbon(name, &parsed.ast)
            .then_some(super::general::NameDesignation::GeneralSystematic),
    )
}

// P-12.1: old isotope/stereo/phane callers explicitly require a preferred
// base spelling. Keep that validation separate from structural construction;
// their full source-qualification migration is still a separate obligation.
pub(crate) fn parse_preferred_hydrocarbon_name(
    name: &str,
) -> Result<EnglishHydrocarbonParseResult, NamingFailure> {
    let mut parsed = parse_hydrocarbon_name(name)?;
    let named = name_hydrocarbon(&parsed.graph)?;
    if named.name != name {
        return Err(invalid(
            "the explicit preferred-only base-name validator requires the selected spelling",
        ));
    }
    parsed.canonical_name = named.name;
    parsed.decisions.extend(named.decisions);
    Ok(parsed)
}

pub(crate) fn parse_public_hydrocarbon_name(
    input: &crate::NameInput,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<crate::NameParseResult>, NamingFailure> {
    // P-12/P-21-P-24: ownership requires a complete structural grammar.
    // Genuine multiple interpretations must not be hidden by a later route.
    match parse_hydrocarbon_ast(&input.name) {
        Ok(_) => {}
        Err(e @ NamingFailure::Ambiguous { .. }) => return Err(e),
        Err(_) => return Ok(None),
    }
    let analysis = analyze_hydrocarbon_name(&input.name)?;
    let mut proof = crate::name_analysis::NameEvidence::from_selection(
        &input.name,
        analysis.supplied.designation,
        analysis.supplied.is_retained,
        &analysis.preferred,
        "P-12.1/P-12.4/P-21/P-22/P-23/P-24/P-31",
    );
    proof.supplied = analysis.supplied;
    let mut warnings = Vec::new();
    let mut decisions = analysis.parsed.decisions;
    let (canonical_name, kind) = match analysis.preferred {
        Ok(named) => {
            warnings.extend(named.warnings);
            decisions.extend(named.decisions);
            (named.name, named.kind)
        }
        Err(reason) => {
            // P-12.4: an independently qualified General source is available
            // even though preferred selection failed; retain its typed reason.
            if proof.supplied.designation.is_some() {
                proof.canonical = crate::NameProperties {
                    qualification_issue: Some(reason.clone()),
                    ..proof.supplied.clone()
                };
            }
            warnings.push(format!("hydrocarbon graph interpreted; optional preferred selection unavailable: {reason:?}"));
            (input.name.clone(), crate::NameKind::Systematic)
        }
    };
    if proof.supplied.designation.is_none() {
        warnings.push(
            "source spelling qualification remains unknown independently of the selected output"
                .into(),
        );
    }
    *evidence = Some(proof);
    Ok(Some(crate::NameParseResult {
        graph: analysis.parsed.graph,
        canonical_name,
        language: crate::NamingLanguage::English,
        kind,
        rule_set: crate::RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings,
    }))
}

// P-61.1/P-14.4 cross-chapter parser: a parent-hydride token embedded before
// a principal suffix may have a numbering direction that is noncanonical for
// the isolated hydrocarbon. Parse its written locants into a graph first;
// the complete suffix name is canonicalized only after the suffix is attached.
pub(super) fn parse_hydrocarbon_parent_before_suffix(
    name: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let ast = parse_hydrocarbon_ast(name)?;
    graph_from_ast(&ast)
}

pub fn parse_hydrocarbon_ast(name: &str) -> Result<EnglishHydrocarbonNameAst, NamingFailure> {
    if name.is_empty() || name.chars().any(char::is_whitespace) {
        return Err(invalid("hydrocarbon name must be one nonempty token"));
    }
    if name == "benzene" {
        return Ok(EnglishHydrocarbonNameAst {
            parent: EnglishHydrocarbonParentAst::Monocycle { carbons: 6 },
            double_bonds: [1, 3, 5].into_iter().map(simple_locant).collect(),
            triple_bonds: Vec::new(),
            substituents: Vec::new(),
        });
    }
    if name == "1,2-didehydrobenzene" {
        // P-31.2.4.1: construct the dehydrobenzene PIN as the benzene
        // mancude parent with the 1-2 bond raised to a triple bond.
        return Ok(EnglishHydrocarbonNameAst {
            parent: EnglishHydrocarbonParentAst::Monocycle { carbons: 6 },
            double_bonds: [3, 5].into_iter().map(simple_locant).collect(),
            triple_bonds: vec![simple_locant(1)],
            substituents: Vec::new(),
        });
    }
    if name == "acetylene" {
        return Ok(EnglishHydrocarbonNameAst {
            parent: EnglishHydrocarbonParentAst::Acyclic { carbons: 2 },
            double_bonds: Vec::new(),
            triple_bonds: vec![simple_locant(1)],
            substituents: Vec::new(),
        });
    }
    if name == "propadiene" {
        return Ok(EnglishHydrocarbonNameAst {
            parent: EnglishHydrocarbonParentAst::Acyclic { carbons: 3 },
            double_bonds: vec![simple_locant(1), simple_locant(2)],
            triple_bonds: Vec::new(),
            substituents: Vec::new(),
        });
    }
    if let Some(prefix) = name.strip_suffix("benzene")
        && !prefix.is_empty()
    {
        // P-52.2.8, PDF p. 455: the preferred examples retain benzene as
        // the parent even when an attached chain is longer.  Reconstruct
        // that ring explicitly instead of sending `heptylbenzene` through
        // the acyclic-parent parser merely because the token does not start
        // with `cyclo`.
        let prefix = if prefix.as_bytes().first().is_some_and(u8::is_ascii_digit) {
            prefix.to_owned()
        } else {
            format!("1-{prefix}")
        };
        return Ok(EnglishHydrocarbonNameAst {
            parent: EnglishHydrocarbonParentAst::Monocycle { carbons: 6 },
            double_bonds: [1, 3, 5].into_iter().map(simple_locant).collect(),
            triple_bonds: Vec::new(),
            substituents: parse_simple_alkyl_prefixes(&prefix, 6)?,
        });
    }

    // P-22.1.1/P-23.2.2/P-24.2.1: detachable substituent prefixes precede
    // the complete cyclic parent.  The earlier parser only found `cyclo`,
    // which made graph-to-name work for substituted monospiro parents while
    // the inverse rejected the same preferred name.  Locate all three
    // executable saturated cyclic parent leaders before treating an initial
    // numeric locant as an acyclic-chain name.
    let embedded_cyclic_parent = ["bicyclo[", "spiro[", "cyclo"]
        .into_iter()
        .filter_map(|leader| name.find(leader).filter(|index| *index > 0))
        .min();
    if !name.starts_with("tricyclo")
        && !name.starts_with("bicyclo[")
        && !name.starts_with("spiro[")
        && !name.starts_with("cyclo")
        && let Some(parent_start) = embedded_cyclic_parent
    {
        let mut ast = parse_hydrocarbon_ast(&name[parent_start..])?;
        let parent_carbons = match ast.parent {
            EnglishHydrocarbonParentAst::Monocycle { carbons } => carbons,
            EnglishHydrocarbonParentAst::Bicyclo { bridges } => bridges.iter().sum::<usize>() + 2,
            EnglishHydrocarbonParentAst::Spiro { rings } => rings.iter().sum::<usize>() + 1,
            EnglishHydrocarbonParentAst::Acyclic { .. } => unreachable!(),
        };
        let raw_prefix = &name[..parent_start];
        let prefix = if raw_prefix
            .as_bytes()
            .first()
            .is_some_and(u8::is_ascii_digit)
        {
            raw_prefix.to_owned()
        } else {
            format!("1-{raw_prefix}")
        };
        ast.substituents = parse_simple_alkyl_prefixes(&prefix, parent_carbons)?;
        return Ok(ast);
    }

    if name.as_bytes().first().is_some_and(u8::is_ascii_digit) {
        return parse_simple_substituted_acyclic(name);
    }

    let (parent_tag, body) = if let Some(rest) = name.strip_prefix("bicyclo[") {
        let (descriptor, body) = rest
            .split_once(']')
            .ok_or_else(|| invalid("unterminated bicyclo descriptor"))?;
        let values = parse_descriptor(descriptor, 3)?;
        (
            EnglishHydrocarbonParentAst::Bicyclo {
                bridges: [values[0], values[1], values[2]],
            },
            body,
        )
    } else if let Some(rest) = name.strip_prefix("spiro[") {
        // P-24.2.1, PDF p. 170: the two numbers count skeletal atoms linked
        // to the spiro atom in each ring, exclude the shared atom, are
        // separated by a full stop, and are cited in ascending order.
        let (descriptor, body) = rest
            .split_once(']')
            .ok_or_else(|| invalid("unterminated spiro descriptor"))?;
        let values = parse_descriptor(descriptor, 2)?;
        (
            EnglishHydrocarbonParentAst::Spiro {
                rings: [values[0], values[1]],
            },
            body,
        )
    } else if let Some(body) = name.strip_prefix("cyclo") {
        (EnglishHydrocarbonParentAst::Monocycle { carbons: 0 }, body)
    } else {
        (EnglishHydrocarbonParentAst::Acyclic { carbons: 0 }, name)
    };

    let (carbons, suffix) = parse_root(body)?;
    let parent = match parent_tag {
        EnglishHydrocarbonParentAst::Acyclic { .. } => {
            EnglishHydrocarbonParentAst::Acyclic { carbons }
        }
        EnglishHydrocarbonParentAst::Monocycle { .. } => {
            if carbons < 3 {
                return Err(invalid("monocycle requires at least three carbons"));
            }
            EnglishHydrocarbonParentAst::Monocycle { carbons }
        }
        EnglishHydrocarbonParentAst::Bicyclo { bridges } => {
            if bridges[0] < bridges[1] || bridges[1] < bridges[2] {
                return Err(invalid("bicyclo bridge lengths must be descending"));
            }
            // P-23.2.2: descriptor arithmetic must match the actual parent;
            // unrepresentable numeric input is invalid, never a Rust overflow.
            if bridges.iter().try_fold(2usize, |n, v| n.checked_add(*v)) != Some(carbons) {
                return Err(invalid("bicyclo descriptor does not match the parent stem"));
            }
            EnglishHydrocarbonParentAst::Bicyclo { bridges }
        }
        EnglishHydrocarbonParentAst::Spiro { rings } => {
            // P-24.2.1: a descriptor is counted without overflow before
            // any graph allocation or numbering operation.
            if rings[0] > rings[1]
                || rings.iter().try_fold(1usize, |n, v| n.checked_add(*v)) != Some(carbons)
            {
                return Err(invalid("spiro descriptor does not match the parent stem"));
            }
            EnglishHydrocarbonParentAst::Spiro { rings }
        }
    };
    reject_ambiguous_unsaturation_omission(&parent, suffix)?;
    let (double_bonds, triple_bonds) =
        if let EnglishHydrocarbonParentAst::Monocycle { carbons } = &parent {
            if MULTIPLIERS
                .get(*carbons)
                .is_some_and(|multiplier| suffix == format!("a{multiplier}ene"))
            {
                // P-31.1.3.3/P-14.3.4.5: a homocyclic cumulene whose
                // entire ring consists of double bonds omits all locants.
                // Reconstruct those bonds from the ring size rather than
                // rejecting the locant-free multiplied ending.
                ((1..=*carbons).map(simple_locant).collect(), Vec::new())
            } else {
                parse_unsaturation_suffix(suffix)?
            }
        } else {
            parse_unsaturation_suffix(suffix)?
        };
    Ok(EnglishHydrocarbonNameAst {
        parent,
        double_bonds,
        triple_bonds,
        substituents: Vec::new(),
    })
}

fn parse_simple_substituted_acyclic(
    name: &str,
) -> Result<EnglishHydrocarbonNameAst, NamingFailure> {
    let mut candidates = Vec::new();
    let mut prefix_failure = None;
    for (index, _) in name.char_indices() {
        if index == 0 {
            continue;
        }
        if let Ok((carbons, suffix)) = parse_root(&name[index..])
            && let Ok((double_bonds, triple_bonds)) = parse_unsaturation_suffix(suffix)
        {
            reject_ambiguous_unsaturation_omission(
                &EnglishHydrocarbonParentAst::Acyclic { carbons },
                suffix,
            )?;
            // P-14.4/P-29/P-46: a word boundary must parse on both
            // sides. A shorter stem inside henicos or pentadec must not
            // overwrite the complete parent and become part of an alkyl word.
            match parse_simple_alkyl_prefixes(&name[..index], carbons) {
                Ok(substituents) => {
                    let ast = EnglishHydrocarbonNameAst {
                        parent: EnglishHydrocarbonParentAst::Acyclic { carbons },
                        double_bonds,
                        triple_bonds,
                        substituents,
                    };
                    if !candidates.contains(&ast) {
                        candidates.push(ast);
                    }
                }
                Err(error) => prefix_failure = Some(error),
            }
        }
    }
    match candidates.len() {
        1 => Ok(candidates.remove(0)),
        // P-12.1/P-14.4: no container-order choice between distinct
        // complete parses; semantic qualification cannot repair a guessed AST.
        n if n > 1 => Err(NamingFailure::Ambiguous {
            message: "multiple complete hydrocarbon parent/substituent parses".into(),
        }),
        _ => Err(
            prefix_failure.unwrap_or_else(|| NamingFailure::Unsupported {
                feature: "substituted name outside the simple unbranched alkyl-prefix grammar"
                    .into(),
                rule_area: "P-29/P-32/P-46 name parsing".into(),
            }),
        ),
    }
}

fn parse_simple_alkyl_prefixes(
    prefix: &str,
    parent_carbons: usize,
) -> Result<Vec<SimpleAlkylSubstituentAst>, NamingFailure> {
    let prefix = prefix.replace("(propan-2-yl)", "propan2yl");
    let parts: Vec<&str> = prefix.split('-').collect();
    if !parts.len().is_multiple_of(2) {
        return Err(NamingFailure::Unsupported {
            feature: "locanted or complex substituent prefix".into(),
            rule_area: "P-29/P-46 name parsing".into(),
        });
    }
    let mut substituents = Vec::new();
    for pair in parts.chunks_exact(2) {
        let locants: Vec<usize> = pair[0]
            .split(',')
            .map(|value| {
                value
                    .parse()
                    .map_err(|_| invalid("invalid substituent locant"))
            })
            .collect::<Result<_, _>>()?;
        if locants.is_empty()
            || locants
                .iter()
                .any(|locant| *locant == 0 || *locant > parent_carbons)
        {
            return Err(invalid("substituent locant is outside the parent"));
        }
        let expected_prefix = MULTIPLIERS
            .get(locants.len())
            .ok_or_else(|| invalid("unsupported substituent multiplier"))?;
        let group_name =
            pair[1]
                .strip_prefix(expected_prefix)
                .ok_or_else(|| NamingFailure::Unsupported {
                    feature: "non-simple alkyl substituent prefix".into(),
                    rule_area: "P-29/P-46 name parsing".into(),
                })?;
        let group_name = group_name
            .strip_prefix('(')
            .and_then(|name| name.strip_suffix(')'))
            .unwrap_or(group_name);
        let (carbons, attachment, double_bonds, triple_bonds) = if group_name == "propan2yl" {
            (3, 2, Vec::new(), Vec::new())
        } else if group_name == "ethenyl" {
            (2, 1, vec![simple_locant(1)], Vec::new())
        } else if group_name == "ethynyl" {
            (2, 1, Vec::new(), vec![simple_locant(1)])
        } else {
            let base = group_name
                .strip_suffix("yl")
                .ok_or_else(|| NamingFailure::Unsupported {
                    feature: "non-simple alkyl substituent prefix".into(),
                    rule_area: "P-29/P-46 name parsing".into(),
                })?;
            (
                parse_alkane_root_exact(base).ok_or_else(|| NamingFailure::Unsupported {
                    feature: "unknown simple alkyl prefix".into(),
                    rule_area: "P-29 name parsing".into(),
                })?,
                1,
                Vec::new(),
                Vec::new(),
            )
        };
        substituents.extend(locants.into_iter().map(|locant| SimpleAlkylSubstituentAst {
            locant,
            carbons,
            attachment,
            double_bonds: double_bonds.clone(),
            triple_bonds: triple_bonds.clone(),
        }));
    }
    Ok(substituents)
}

fn parse_descriptor(text: &str, count: usize) -> Result<Vec<usize>, NamingFailure> {
    let values: Vec<usize> = text
        .split('.')
        .map(|value| {
            value
                .parse()
                .map_err(|_| invalid("descriptor contains a nonnumeric bridge length"))
        })
        .collect::<Result<_, _>>()?;
    if values.len() != count {
        return Err(invalid("descriptor has the wrong number of components"));
    }
    Ok(values)
}

fn parse_root(body: &str) -> Result<(usize, &str), NamingFailure> {
    // P-21.2.1/P-14.2.1: inspect only token boundaries of the supplied
    // word. Preserve the former descending-count resolution among exact
    // stem prefixes; this ordering is lexical, never a chemical tie-break.
    let mut selected = None;
    for end in body
        .char_indices()
        .map(|(index, _)| index)
        .skip(1)
        .chain(std::iter::once(body.len()))
    {
        if let Some(carbons) = parse_alkane_root(&body[..end])
            && selected.is_none_or(|(previous, _)| carbons > previous)
        {
            selected = Some((carbons, &body[end..]));
        }
    }
    if let Some(selected) = selected {
        return Ok(selected);
    }
    Err(NamingFailure::Unsupported {
        feature: "unknown, substituted, or beyond-Table-1.4 hydrocarbon stem".into(),
        rule_area: "current English hydrocarbon parser slice".into(),
    })
}

fn parse_alkane_root_exact(root: &str) -> Option<usize> {
    parse_alkane_root(root)
}

// P-14.3.3/P-31.1.1: beyond C3 a bare acyclic ene/yne token
// does not select a unique bond. Never turn a missing locant into bond1.
fn reject_ambiguous_unsaturation_omission(
    parent: &EnglishHydrocarbonParentAst,
    suffix: &str,
) -> Result<(), NamingFailure> {
    if matches!(parent,EnglishHydrocarbonParentAst::Acyclic {carbons} if *carbons>3)
        && matches!(suffix, "ene" | "yne")
    {
        return Err(NamingFailure::Ambiguous {
            message: "acyclic multiple-bond locant omitted where distinct bond positions exist"
                .into(),
        });
    }
    Ok(())
}

fn parse_unsaturation_suffix(
    suffix: &str,
) -> Result<(Vec<BondLocantAst>, Vec<BondLocantAst>), NamingFailure> {
    match suffix {
        "ane" => return Ok((Vec::new(), Vec::new())),
        "ene" => return Ok((vec![simple_locant(1)], Vec::new())),
        "yne" => return Ok((Vec::new(), vec![simple_locant(1)])),
        _ => {}
    }
    let suffix = suffix
        .strip_prefix("a-")
        .or_else(|| suffix.strip_prefix('-'))
        .ok_or_else(|| invalid("unrecognized hydrocarbon ending"))?;
    let parts: Vec<&str> = suffix.split('-').collect();
    if !parts.len().is_multiple_of(2) {
        return Err(invalid("unsaturation locants and endings are unbalanced"));
    }
    let mut doubles = Vec::new();
    let mut triples = Vec::new();
    for pair in parts.chunks_exact(2) {
        let locants = parse_locants(pair[0])?;
        let ending = pair[1];
        let target = if ending.ends_with("yne") {
            &mut triples
        } else if ending.ends_with("ene") || ending.ends_with("en") {
            &mut doubles
        } else {
            return Err(invalid("unsupported unsaturation ending"));
        };
        let expected = ending_multiplier(ending)
            .ok_or_else(|| invalid("unsupported unsaturation multiplier"))?;
        if locants.len() != expected {
            return Err(invalid(
                "unsaturation multiplier does not match its locants",
            ));
        }
        target.extend(locants);
    }
    if doubles.is_empty() && triples.is_empty() {
        return Err(invalid("name has no parsed unsaturation"));
    }
    Ok((doubles, triples))
}

fn ending_multiplier(ending: &str) -> Option<usize> {
    if matches!(ending, "ene" | "en" | "yne") {
        return Some(1);
    }
    let ending = ending
        .strip_suffix("ene")
        .or_else(|| ending.strip_suffix("yne"))
        .or_else(|| ending.strip_suffix("en"))?;
    MULTIPLIERS.iter().position(|prefix| *prefix == ending)
}

fn parse_locants(text: &str) -> Result<Vec<BondLocantAst>, NamingFailure> {
    text.split(',')
        .map(|part| {
            if let Some((lower, higher)) = part.strip_suffix(')').and_then(|v| v.split_once('(')) {
                Ok(BondLocantAst {
                    lower: lower.parse().map_err(|_| invalid("invalid bond locant"))?,
                    higher: Some(
                        higher
                            .parse()
                            .map_err(|_| invalid("invalid compound locant"))?,
                    ),
                })
            } else {
                Ok(simple_locant(
                    part.parse().map_err(|_| invalid("invalid bond locant"))?,
                ))
            }
        })
        .collect()
}

fn simple_locant(lower: usize) -> BondLocantAst {
    BondLocantAst {
        lower,
        higher: None,
    }
}

pub(crate) fn graph_from_ast(
    ast: &EnglishHydrocarbonNameAst,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let (parent_carbons, mut edges) = match ast.parent {
        EnglishHydrocarbonParentAst::Acyclic { carbons } => (
            carbons,
            (1..carbons).map(|locant| (locant, locant + 1)).collect(),
        ),
        EnglishHydrocarbonParentAst::Monocycle { carbons } => {
            let mut edges: Vec<(usize, usize)> =
                (1..carbons).map(|locant| (locant, locant + 1)).collect();
            edges.push((carbons, 1));
            (carbons, edges)
        }
        EnglishHydrocarbonParentAst::Bicyclo { bridges } => bicyclo_edges(bridges),
        EnglishHydrocarbonParentAst::Spiro { rings } => spiro_edges(rings),
    };
    let mut kinds = vec![BondKind::Single; edges.len()];
    for (locant, kind) in ast
        .double_bonds
        .iter()
        .map(|locant| (locant, BondKind::Double))
        .chain(
            ast.triple_bonds
                .iter()
                .map(|locant| (locant, BondKind::Triple)),
        )
    {
        if locant.lower == 0 || locant.lower > parent_carbons {
            return Err(invalid("bond locant is outside the parent"));
        }
        // P-21.2.1/P-31.1.1: only cyclic parents have a closing edge.
        if matches!(ast.parent, EnglishHydrocarbonParentAst::Acyclic { .. })
            && locant.higher.is_none()
            && locant.lower == parent_carbons
        {
            return Err(invalid(
                "acyclic terminal bond locant has no next parent atom",
            ));
        }
        let index = if let Some(higher) = locant.higher {
            if higher == 0 || higher > parent_carbons {
                return Err(invalid("compound bond locant is outside the parent"));
            }
            edges
                .iter()
                .position(|edge| same_edge(*edge, (locant.lower, higher)))
        } else {
            edges
                .iter()
                .position(|edge| same_edge(*edge, (locant.lower, locant.lower + 1)))
                .or_else(|| {
                    edges
                        .iter()
                        .position(|edge| same_edge(*edge, (locant.lower, 1)))
                })
        }
        .ok_or_else(|| invalid("multiple-bond locant is not an edge of the parent"))?;
        if kinds[index] != BondKind::Single {
            return Err(invalid("the same parent bond is cited more than once"));
        }
        kinds[index] = kind;
    }
    let mut carbons = parent_carbons;
    for substituent in &ast.substituents {
        if substituent.locant == 0 || substituent.locant > parent_carbons {
            return Err(invalid("substituent locant is outside the parent"));
        }
        let first = carbons + 1;
        let mut previous = None;
        for _ in 0..substituent.carbons {
            carbons += 1;
            if let Some(previous) = previous {
                edges.push((previous, carbons));
                kinds.push(BondKind::Single);
            }
            previous = Some(carbons);
        }
        for (locant, kind) in substituent
            .double_bonds
            .iter()
            .map(|locant| (locant, BondKind::Double))
            .chain(
                substituent
                    .triple_bonds
                    .iter()
                    .map(|locant| (locant, BondKind::Triple)),
            )
        {
            if locant.higher.is_some() || locant.lower == 0 || locant.lower >= substituent.carbons {
                return Err(invalid(
                    "substituent multiple-bond locant is outside the prefix",
                ));
            }
            let left = first + locant.lower - 1;
            let right = first + locant.lower;
            let index = edges
                .iter()
                .position(|edge| same_edge(*edge, (left, right)))
                .ok_or_else(|| invalid("substituent multiple-bond locant is not an edge"))?;
            kinds[index] = kind;
        }
        edges.push((substituent.locant, first + substituent.attachment - 1));
        kinds.push(BondKind::Single);
    }
    let mut valence = vec![0usize; carbons];
    for (index, &(left, right)) in edges.iter().enumerate() {
        let order = match kinds[index] {
            BondKind::Single => 1,
            BondKind::Double => 2,
            BondKind::Triple => 3,
            _ => unreachable!(),
        };
        valence[left - 1] += order;
        valence[right - 1] += order;
    }
    if valence.iter().any(|value| *value > 4) {
        return Err(invalid("parsed name gives carbon a valence above four"));
    }
    let atoms = valence
        .into_iter()
        .enumerate()
        .map(|(index, value)| AtomV1 {
            id: format!("a{}", index + 1),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: (4 - value) as u8,
        })
        .collect();
    let bonds = edges
        .drain(..)
        .enumerate()
        .map(|(index, (left, right))| BondV1 {
            id: format!("b{}", index + 1),
            atoms: [format!("a{left}"), format!("a{right}")],
            kind: kinds[index],
            dative_direction: None,
        })
        .collect();
    Ok(ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..=carbons).map(|index| format!("a{index}")).collect(),
            count: 1,
        }],
        assumptions: Vec::<GraphAssumptionV1>::new(),
    })
}

fn bicyclo_edges(bridges: [usize; 3]) -> (usize, Vec<(usize, usize)>) {
    let second_bridgehead = bridges[0] + 2;
    let carbons = bridges.iter().sum::<usize>() + 2;
    let mut edges = Vec::new();
    for locant in 1..second_bridgehead {
        edges.push((locant, locant + 1));
    }
    let mut next = second_bridgehead + 1;
    let mut previous = second_bridgehead;
    for _ in 0..bridges[1] {
        edges.push((previous, next));
        previous = next;
        next += 1;
    }
    edges.push((previous, 1));
    previous = 1;
    for _ in 0..bridges[2] {
        edges.push((previous, next));
        previous = next;
        next += 1;
    }
    edges.push((previous, second_bridgehead));
    (carbons, edges)
}

fn spiro_edges(rings: [usize; 2]) -> (usize, Vec<(usize, usize)>) {
    // P-24.2.1, PDF p. 170: number the smaller ring first from an atom next
    // to the spiro atom, pass through the spiro atom, then continue around
    // the second ring.  With the canonical ascending descriptor, the shared
    // atom therefore receives locant rings[0] + 1.
    let spiro = rings[0] + 1;
    let carbons = rings.iter().sum::<usize>() + 1;
    let mut edges: Vec<(usize, usize)> = (1..spiro).map(|locant| (locant, locant + 1)).collect();
    edges.push((spiro, 1));
    if spiro < carbons {
        edges.push((spiro, spiro + 1));
        edges.extend(((spiro + 1)..carbons).map(|locant| (locant, locant + 1)));
        edges.push((carbons, spiro));
    }
    (carbons, edges)
}

fn same_edge(left: (usize, usize), right: (usize, usize)) -> bool {
    (left.0 == right.0 && left.1 == right.1) || (left.0 == right.1 && left.1 == right.0)
}

fn invalid(message: &str) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}
