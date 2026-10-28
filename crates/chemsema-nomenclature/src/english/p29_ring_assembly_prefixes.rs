//! P-29.3.5 ring-assembly substituent prefixes.
//!
//! These are molecular fragments, not closed-shell parent hydrides.  The
//! free valences are represented in `ChemicalGraphV1` by doublet radical
//! centers for `yl` and by triplet markers for two-free-valence `ylidene`
//! sites. That representation follows the existing P-32 fragment convention
//! gives the public graph API a bidirectional identity for the printed
//! prefixes without pretending that a free valence is an implicit hydrogen.

use std::collections::HashMap;

use crate::english::advanced::{AssemblyBond, RingAssembly, RingJunction};
use crate::english::cross_chapter::{
    AdvancedParentParse, isomorphism_assignments, name_unmodified_ring_assembly_parent,
    parse_unmodified_ring_assembly_parent,
};
use crate::english::fundamentals::{basic_numerical_term, parse_basic_numerical_term};
use crate::english::p28_ring_assemblies::{
    name_p28_branched_ring_assembly, parse_p28_branched_ring_assembly,
};
use crate::graph::{ChemicalGraphV1, RadicalState};
use crate::smiles::parse_smiles;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P29RingAssemblyPrefixParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

struct PrefixSpec {
    name: &'static str,
    graph: fn() -> Result<ChemicalGraphV1, NamingFailure>,
}

const PREFIX_SPECS: &[PrefixSpec] = &[
    PrefixSpec {
        name: "[1,1′-biphenyl]-4-yl",
        graph: biphenyl_4_yl,
    },
    PrefixSpec {
        name: "[1,1′-biphenyl]-2,4′-diyl",
        graph: biphenyl_2_4_prime_diyl,
    },
    PrefixSpec {
        name: "[1,1′-bi(cyclohexan)]-4-yl-4′-ylidene",
        graph: bicyclohexan_yl_ylidene,
    },
    PrefixSpec {
        name: "[2,2′-bipyridin]-5-yl",
        graph: bipyridin_5_yl,
    },
    PrefixSpec {
        name: "[1¹,2¹:2³,3¹-terphenyl]-1⁴,2⁴-diyl",
        graph: meta_terphenyl_diyl,
    },
    PrefixSpec {
        name: "[1¹,2¹:2⁴,3¹-terphenyl]-1⁴,2³-diyl",
        graph: para_terphenyl_diyl,
    },
    PrefixSpec {
        name: "[1,2′-binaphthalen]-1′,5-diyl",
        graph: binaphthalen_diyl,
    },
    PrefixSpec {
        name: "[1,2′-binaphthalen]-4(1H)-ylidene",
        graph: binaphthalen_ylidene,
    },
];

pub(crate) fn parse_p29_ring_assembly_prefix(
    name: &str,
) -> Result<P29RingAssemblyPrefixParse, NamingFailure> {
    if let Some(specification) = PREFIX_SPECS
        .iter()
        .find(|specification| specification.name == name)
    {
        return Ok(P29RingAssemblyPrefixParse {
            graph: (specification.graph)()?,
            canonical_name: specification.name.into(),
            decisions: decisions(),
        });
    }
    parse_generic_polyphenyl_prefix(name)
}

pub(crate) fn name_p29_ring_assembly_prefix(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for specification in PREFIX_SPECS {
        let candidate = (specification.graph)()?;
        if graph.atoms.len() == candidate.atoms.len()
            && graph.bonds.len() == candidate.bonds.len()
            && graph.is_isomorphic_to(&candidate).map_err(invalid)?
        {
            return Ok(NamingResult {
                name: specification.name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: decisions(),
                warnings: Vec::new(),
            });
        }
    }
    name_generic_polyphenyl_prefix(graph)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum FreeValenceKind {
    Yl,
    Ylidene,
    Ylidyne,
}

#[derive(Clone, Copy)]
enum AssemblyLocantStyle {
    Prime,
    Composite,
}

fn name_generic_polyphenyl_prefix(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    // P-29.3.5, PDF pp. 304-305: the ring-assembly junction numbering is
    // selected first under P-28; only then are free-valence locants compared.
    // Restore the closed-shell P-28 parent, obtain its preferred numbering
    // through the real parent route, and compare every symmetry-compatible
    // mapping by the complete free-valence locant sequence.
    let (parent_graph, actual_free_valences) = restore_parent(graph)?;
    let (parent_name, canonical, locant_style) = recover_numbered_parent(&parent_graph)?;
    let mappings = isomorphism_assignments(&canonical, &parent_graph).map_err(invalid)?;
    let mut candidates = Vec::new();
    for mapping in mappings {
        let mut locants = Vec::new();
        for (canonical_index, actual_index) in mapping.iter().copied().enumerate() {
            if let Some(kind) = actual_free_valences.get(&actual_index).copied() {
                locants.push((
                    assembly_atom_locant(&canonical.atoms[canonical_index].id, locant_style)?,
                    kind,
                ));
            }
        }
        if locants.len() == actual_free_valences.len() {
            locants.sort_by(|left, right| left.0.cmp(&right.0));
            candidates.push(locants);
        }
    }
    candidates.sort_by(|left, right| {
        free_valence_locant_key(left)
            .cmp(&free_valence_locant_key(right))
            .then_with(|| left.cmp(right))
    });
    let selected = candidates
        .into_iter()
        .next()
        .ok_or_else(|| unsupported("P-28 parent numbering could not be mapped to the fragment"))?;
    let suffix = render_free_valence_suffixes(&selected)?;
    let name = format!("[{}]-{suffix}", elide_parent_final_e(&parent_name));
    Ok(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: decisions(),
        warnings: Vec::new(),
    })
}

fn parse_generic_polyphenyl_prefix(
    name: &str,
) -> Result<P29RingAssemblyPrefixParse, NamingFailure> {
    // P-29.3.5, PDF p. 305: except for the special biphenyl method, parent
    // locants are bracketed and `yl`/`ylidene` are added after elision of
    // terminal `e`. The P-28 parser supplies and canonicalizes the parent.
    let (parent_text, suffix_text) = name
        .strip_prefix('[')
        .and_then(|value| value.split_once("]-"))
        .ok_or_else(|| unsupported(name))?;
    let (parent, locant_style) = parse_numbered_parent(parent_text)?;
    let free_valences = parse_free_valence_suffixes(suffix_text)?;
    let atom_index = parent
        .graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.clone(), index))
        .collect::<HashMap<_, _>>();
    let mut graph = parent.graph;
    for (locant, kind) in free_valences {
        let id = assembly_atom_id(&locant, locant_style)?;
        let index = atom_index
            .get(&id)
            .copied()
            .ok_or_else(|| invalid(format!("P-29.3.5 locant {locant} is outside the parent")))?;
        let atom = &mut graph.atoms[index];
        let (hydrogens, radical) = match kind {
            FreeValenceKind::Yl => (1, RadicalState::Doublet),
            FreeValenceKind::Ylidene => (2, RadicalState::Triplet),
            FreeValenceKind::Ylidyne => (3, RadicalState::Quartet),
        };
        atom.implicit_hydrogens =
            atom.implicit_hydrogens
                .checked_sub(hydrogens)
                .ok_or_else(|| {
                    invalid(format!(
                        "P-29.3.5 locant {locant} lacks {hydrogens} removable hydrogen(s)"
                    ))
                })?;
        atom.radical = radical;
    }
    graph.validate().map_err(invalid)?;
    let canonical_name = name_generic_polyphenyl_prefix(&graph)?.name;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-29.3.5 prefix; canonical form is {canonical_name}"
        )));
    }
    Ok(P29RingAssemblyPrefixParse {
        graph,
        canonical_name,
        decisions: decisions(),
    })
}

fn recover_numbered_parent(
    graph: &ChemicalGraphV1,
) -> Result<(String, ChemicalGraphV1, AssemblyLocantStyle), NamingFailure> {
    if let Ok(parent) = name_p28_branched_ring_assembly(graph) {
        let canonical = parse_p28_branched_ring_assembly(&parent.name)?.graph;
        return Ok((parent.name, canonical, AssemblyLocantStyle::Composite));
    }
    let (name, _) = name_unmodified_ring_assembly_parent(graph).map_err(unsupported)?;
    let parsed = parse_unmodified_ring_assembly_parent(&name).map_err(unsupported)?;
    let style = if name.contains("-bi(") {
        AssemblyLocantStyle::Prime
    } else {
        AssemblyLocantStyle::Composite
    };
    Ok((name, parsed.graph, style))
}

fn parse_numbered_parent(
    displayed: &str,
) -> Result<(AdvancedParentParse, AssemblyLocantStyle), NamingFailure> {
    // P-29.3.5, PDF p. 305: the displayed bracket parent has its terminal
    // `e` elided. Try the literal parent first, then restore that one letter
    // before asking the P-28 grammar to reconstruct the numbered graph.
    let candidates = if displayed.ends_with(')') {
        let mut restored = displayed.to_owned();
        let close = restored
            .rfind(')')
            .ok_or_else(|| invalid("P-29.3.5 parent lacks a closing parenthesis".into()))?;
        restored.insert(close, 'e');
        vec![displayed.to_owned(), restored]
    } else {
        vec![displayed.to_owned(), format!("{displayed}e")]
    };
    for candidate in candidates {
        if let Ok(parsed) = parse_p28_branched_ring_assembly(&candidate) {
            return Ok((
                AdvancedParentParse {
                    graph: parsed.graph,
                    canonical_name: parsed.canonical_name,
                    decisions: parsed.decisions,
                },
                AssemblyLocantStyle::Composite,
            ));
        }
        if let Ok(parsed) = parse_unmodified_ring_assembly_parent(&candidate) {
            let style = if candidate.contains("-bi(") {
                AssemblyLocantStyle::Prime
            } else {
                AssemblyLocantStyle::Composite
            };
            return Ok((parsed, style));
        }
    }
    Err(unsupported(
        "bracketed fragment parent is not a supported P-28 ring assembly",
    ))
}

fn elide_parent_final_e(parent: &str) -> String {
    // P-29.3.5, PDF p. 305: method (2) elides the final `e` of the parent
    // hydride before the free-valence suffix.
    if parent.ends_with("e)") {
        let mut value = parent.to_owned();
        value.remove(value.len() - 2);
        value
    } else if parent.ends_with('e') {
        parent[..parent.len() - 1].to_owned()
    } else {
        parent.to_owned()
    }
}

fn restore_parent(
    graph: &ChemicalGraphV1,
) -> Result<(ChemicalGraphV1, HashMap<usize, FreeValenceKind>), NamingFailure> {
    let mut parent = graph.clone();
    let mut free_valences = HashMap::new();
    for (index, atom) in parent.atoms.iter_mut().enumerate() {
        // P-29.2(2): `yl` denotes loss of one hydrogen and `ylidene` loss
        // of two hydrogens from one parent atom. GraphV1 uses the existing
        // doublet/triplet fragment convention to keep those cases distinct.
        let (hydrogens, kind) = match atom.radical {
            RadicalState::None => continue,
            RadicalState::Doublet => (1, FreeValenceKind::Yl),
            RadicalState::Triplet => (2, FreeValenceKind::Ylidene),
            RadicalState::Quartet => (3, FreeValenceKind::Ylidyne),
            RadicalState::Singlet => {
                return Err(unsupported(
                    "singlet fragment centers are not a P-29.2 parent-hydrogen-loss representation",
                ));
            }
        };
        atom.implicit_hydrogens =
            atom.implicit_hydrogens
                .checked_add(hydrogens)
                .ok_or_else(|| {
                    invalid("implicit hydrogen overflow while restoring P-28 parent".into())
                })?;
        atom.radical = RadicalState::None;
        free_valences.insert(index, kind);
    }
    if free_valences.is_empty() {
        return Err(unsupported(
            "P-29.3.5 fragment requires at least one free valence",
        ));
    }
    parent.validate().map_err(invalid)?;
    Ok((parent, free_valences))
}

fn parse_free_valence_suffixes(
    value: &str,
) -> Result<Vec<(String, FreeValenceKind)>, NamingFailure> {
    let fields = value.split('-').collect::<Vec<_>>();
    if fields.len() % 2 != 0 {
        return Err(invalid(
            "P-29.3.5 free-valence locants and suffixes must alternate".into(),
        ));
    }
    let mut output = Vec::new();
    for pair in fields.chunks_exact(2) {
        let locants = pair[0].split(',').map(str::to_owned).collect::<Vec<_>>();
        let (count, kind) = if pair[1] == "yl" {
            (1, FreeValenceKind::Yl)
        } else if pair[1] == "ylidene" {
            (1, FreeValenceKind::Ylidene)
        } else if pair[1] == "ylidyne" {
            (1, FreeValenceKind::Ylidyne)
        } else if let Some(multiplier) = pair[1].strip_suffix("ylidyne") {
            (
                parse_basic_numerical_term(multiplier).map_err(invalid)?,
                FreeValenceKind::Ylidyne,
            )
        } else if let Some(multiplier) = pair[1].strip_suffix("ylidene") {
            (
                parse_basic_numerical_term(multiplier).map_err(invalid)?,
                FreeValenceKind::Ylidene,
            )
        } else if let Some(multiplier) = pair[1].strip_suffix("yl") {
            (
                parse_basic_numerical_term(multiplier).map_err(invalid)?,
                FreeValenceKind::Yl,
            )
        } else {
            return Err(unsupported(pair[1]));
        };
        if count != locants.len() {
            return Err(invalid(format!(
                "P-29.3.5 suffix {} does not match its locant count",
                pair[1]
            )));
        }
        output.extend(locants.into_iter().map(|locant| (locant, kind)));
    }
    if output.is_empty() {
        return Err(invalid("P-29.3.5 prefix has no free valence".into()));
    }
    Ok(output)
}

fn render_free_valence_suffixes(
    values: &[(String, FreeValenceKind)],
) -> Result<String, NamingFailure> {
    // P-29.2(2), PDF p. 300: low locants are assigned in the suffix order
    // `yl`, `ylidene`, `ylidyne`.
    let mut fields = Vec::new();
    for kind in [
        FreeValenceKind::Yl,
        FreeValenceKind::Ylidene,
        FreeValenceKind::Ylidyne,
    ] {
        let locants = values
            .iter()
            .filter_map(|(locant, candidate)| (*candidate == kind).then_some(locant.clone()))
            .collect::<Vec<_>>();
        if locants.is_empty() {
            continue;
        }
        let base = match kind {
            FreeValenceKind::Yl => "yl",
            FreeValenceKind::Ylidene => "ylidene",
            FreeValenceKind::Ylidyne => "ylidyne",
        };
        let suffix = if locants.len() == 1 {
            base.into()
        } else {
            format!(
                "{}{base}",
                basic_numerical_term(locants.len()).map_err(invalid)?
            )
        };
        fields.push(format!("{}-{suffix}", locants.join(",")));
    }
    Ok(fields.join("-"))
}

fn free_valence_locant_key(values: &[(String, FreeValenceKind)]) -> Vec<(u8, usize, usize)> {
    let mut key = values
        .iter()
        .filter_map(|(locant, kind)| {
            let (component, atom) = if locant.chars().any(|character| {
                matches!(
                    character,
                    '⁰' | '¹' | '²' | '³' | '⁴' | '⁵' | '⁶' | '⁷' | '⁸' | '⁹'
                )
            }) {
                parse_polyphenyl_composite_locant(locant).ok()?
            } else {
                let normalized = locant.replace('\'', "′");
                let atom_text = normalized.trim_end_matches('′');
                (
                    normalized[atom_text.len()..].chars().count() + 1,
                    atom_text.parse::<usize>().ok()?,
                )
            };
            Some((
                match kind {
                    FreeValenceKind::Yl => 0,
                    FreeValenceKind::Ylidene => 1,
                    FreeValenceKind::Ylidyne => 2,
                },
                component,
                atom,
            ))
        })
        .collect::<Vec<_>>();
    key.sort_unstable();
    key
}

fn assembly_atom_locant(id: &str, style: AssemblyLocantStyle) -> Result<String, NamingFailure> {
    let (ring, atom) = id
        .strip_prefix('r')
        .and_then(|value| value.split_once("-a"))
        .ok_or_else(|| unsupported("P-28 parent does not expose ring-assembly atom numbering"))?;
    let component = ring
        .parse::<usize>()
        .map_err(|error| invalid(error.to_string()))?;
    let atom = atom
        .parse::<usize>()
        .map_err(|error| invalid(error.to_string()))?;
    match style {
        AssemblyLocantStyle::Composite => Ok(format!("{component}{}", superscript_number(atom)?)),
        AssemblyLocantStyle::Prime => Ok(format!(
            "{atom}{}",
            "′".repeat(component.checked_sub(1).ok_or_else(|| {
                invalid("P-29.3.5 assembly component numbering starts at one".into())
            })?)
        )),
    }
}

fn assembly_atom_id(locant: &str, style: AssemblyLocantStyle) -> Result<String, NamingFailure> {
    let (component, atom) = match style {
        AssemblyLocantStyle::Composite => parse_polyphenyl_composite_locant(locant)?,
        AssemblyLocantStyle::Prime => {
            let normalized = locant.replace('\'', "′");
            let atom_text = normalized.trim_end_matches('′');
            let primes = normalized[atom_text.len()..].chars().count();
            (
                primes + 1,
                atom_text
                    .parse::<usize>()
                    .map_err(|error| invalid(error.to_string()))?,
            )
        }
    };
    Ok(format!("r{component}-a{atom}"))
}

fn parse_polyphenyl_composite_locant(value: &str) -> Result<(usize, usize), NamingFailure> {
    let boundary = value
        .find(|character: char| !character.is_ascii_digit())
        .ok_or_else(|| invalid("P-29.3.5 composite locant lacks a superscript".into()))?;
    let component = value[..boundary]
        .parse::<usize>()
        .map_err(|error| invalid(error.to_string()))?;
    let mut atom = String::new();
    for character in value[boundary..].chars() {
        atom.push(match character {
            '⁰' => '0',
            '¹' => '1',
            '²' => '2',
            '³' => '3',
            '⁴' => '4',
            '⁵' => '5',
            '⁶' => '6',
            '⁷' => '7',
            '⁸' => '8',
            '⁹' => '9',
            _ => return Err(invalid("P-29.3.5 locant is not superscripted".into())),
        });
    }
    Ok((
        component,
        atom.parse::<usize>()
            .map_err(|error| invalid(error.to_string()))?,
    ))
}

fn superscript_number(value: usize) -> Result<String, NamingFailure> {
    value
        .to_string()
        .chars()
        .map(|digit| match digit {
            '0' => Ok('⁰'),
            '1' => Ok('¹'),
            '2' => Ok('²'),
            '3' => Ok('³'),
            '4' => Ok('⁴'),
            '5' => Ok('⁵'),
            '6' => Ok('⁶'),
            '7' => Ok('⁷'),
            '8' => Ok('⁸'),
            '9' => Ok('⁹'),
            _ => Err(invalid("nondecimal P-29.3.5 locant".into())),
        })
        .collect()
}

fn biphenyl_4_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.5, PDF p. 305: the 1,1' junction is fixed before the free
    // valence at 4.  OPSIN 2.9 independently gives the same C12H9 fragment.
    radical_smiles(
        "C1(=CC=[CH0]C=C1)C1=CC=CC=C1",
        &[("a4", RadicalState::Doublet)],
    )
}

fn biphenyl_2_4_prime_diyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.5, PDF p. 305: both printed free valences are retained as
    // separate doublet sites, at unprimed 2 and primed 4.
    radical_smiles(
        "C1(=[CH0]C=CC=C1)C1=CC=[CH0]C=C1",
        &[
            ("a2", RadicalState::Doublet),
            ("a10", RadicalState::Doublet),
        ],
    )
}

fn bicyclohexan_yl_ylidene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.5, PDF p. 305: `yl` removes one H at ring-1 locant 4, whereas
    // `ylidene` removes two H at ring-2 locant 4'.  They are therefore a
    // doublet and a two-free-valence triplet marker, not two interchangeable
    // textual suffixes.
    radical_smiles(
        "C1(CC[CH]CC1)C1CC[CH0]CC1",
        &[
            ("a4", RadicalState::Doublet),
            ("a10", RadicalState::Triplet),
        ],
    )
}

fn bipyridin_5_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.5, PDF p. 305: both pyridine nitrogens retain locant 1, the
    // assembly junction is 2,2', and the free valence is at unprimed 5.
    radical_smiles(
        "N1=C(C=C[CH0]=C1)C1=NC=CC=C1",
        &[("a5", RadicalState::Doublet)],
    )
}

fn meta_terphenyl_diyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.5, PDF p. 305: junctions 1^1,2^1 and 2^3,3^1 precede the
    // free-valence comparison; the two `yl` sites are 1^4 and 2^4.
    let mut graph = terphenyl_graph(3)?;
    mark_free_valence(&mut graph, "r1-a4", RadicalState::Doublet, 1)?;
    mark_free_valence(&mut graph, "r2-a4", RadicalState::Doublet, 1)?;
    Ok(graph)
}

fn para_terphenyl_diyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.5, PDF p. 305: the second source isomer has the 2^4 parent
    // junction and free valences at 1^4 and 2^3.
    let mut graph = terphenyl_graph(4)?;
    mark_free_valence(&mut graph, "r1-a4", RadicalState::Doublet, 1)?;
    mark_free_valence(&mut graph, "r2-a3", RadicalState::Doublet, 1)?;
    Ok(graph)
}

fn binaphthalen_diyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.5, PDF pp. 305-306: OPSIN 2.9 was used only to cross-check the
    // printed 1,2' binaphthalene connectivity.  The two free valences remain
    // explicit doublet centers in GraphV1.
    radical_smiles(
        "C1(=CC=CC2=[CH0]C=CC=C12)C1=[CH0]C2=CC=CC=C2C=C1",
        &[
            ("a6", RadicalState::Doublet),
            ("a12", RadicalState::Doublet),
        ],
    )
}

fn binaphthalen_ylidene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.5, PDF p. 306: the indicated 1H form supplies the saturated
    // carbon from which both hydrogens are removed at locant 4.  The
    // resulting `ylidene` site uses the two-free-valence triplet marker.
    radical_smiles(
        "C1(C=C[CH0]C2=CC=CC=C12)C1=CC2=CC=CC=C2C=C1",
        &[("a4", RadicalState::Triplet)],
    )
}

fn radical_smiles(
    smiles: &str,
    centers: &[(&str, RadicalState)],
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.5 (PDF305-306): derive explicit free valences from the
    // hydrogenated parent. Do not ask a molecular SMILES adapter to guess
    // spin from a multi-free-valence token before applying this operation.
    let parent=smiles.replace("[CH0]","C").replace("[CH]","C");
    let mut graph = parse_smiles(&parent).map_err(|error| invalid(error.to_string()))?;
    for (id, radical) in centers {
        let removed=match radical {
            RadicalState::Doublet=>1,RadicalState::Triplet=>2,
            _=>return Err(invalid("P-29.3.5 source builder requires a specified single/double free valence".into())),
        };
        mark_free_valence(&mut graph,id,radical.clone(),removed)?;
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn terphenyl_graph(second_junction_atom: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    let benzene = parse_smiles("c1ccccc1").map_err(|error| invalid(error.to_string()))?;
    let assembly = RingAssembly {
        component_names: vec!["benzene".into(); 3],
        component_graphs: vec![benzene; 3],
        junctions: vec![
            RingJunction {
                left_component: 0,
                left_atom: "a1".into(),
                right_component: 1,
                right_atom: "a1".into(),
                bond: AssemblyBond::Single,
            },
            RingJunction {
                left_component: 1,
                left_atom: format!("a{second_junction_atom}"),
                right_component: 2,
                right_atom: "a1".into(),
                bond: AssemblyBond::Single,
            },
        ],
    };
    let mut graph = assembly.graph().map_err(invalid)?;
    for id in [
        "r1-a1",
        "r2-a1",
        &format!("r2-a{second_junction_atom}"),
        "r3-a1",
    ] {
        consume_hydrogen(&mut graph, id)?;
    }
    Ok(graph)
}

fn mark_free_valence(
    graph: &mut ChemicalGraphV1,
    id: &str,
    radical: RadicalState,
    hydrogens: u8,
) -> Result<(), NamingFailure> {
    let atom = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == id)
        .ok_or_else(|| invalid(format!("P-29.3.5 free-valence atom {id} is absent")))?;
    atom.implicit_hydrogens = atom
        .implicit_hydrogens
        .checked_sub(hydrogens)
        .ok_or_else(|| invalid(format!("P-29.3.5 free-valence atom {id} lacks hydrogen")))?;
    atom.radical = radical;
    Ok(())
}

fn consume_hydrogen(graph: &mut ChemicalGraphV1, id: &str) -> Result<(), NamingFailure> {
    mark_free_valence(graph, id, RadicalState::None, 1)
}

fn decisions() -> Vec<RuleDecision> {
    vec![
        RuleDecision {
            rule_id: "en.iupac2013.p29.3.5".into(),
            source_section: "P-29.3.5".into(),
            summary: "formed a ring-assembly substituent prefix after minimizing junction locants before free-valence locants".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p29.2".into(),
            source_section: "P-29.2".into(),
            summary: "represented yl, ylidene, and ylidyne free valences as distinct graph centers and cited them in suffix priority order".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p28".into(),
            source_section: "P-28".into(),
            summary: "retained the numbered ring-assembly parent used to derive the fragment".into(),
        },
    ]
}

fn invalid(message: String) -> NamingFailure {
    NamingFailure::InvalidInput { message }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-29.3.5 ring-assembly substituent prefixes".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_printed_p29_3_5_prefix_has_an_attributed_fragment_graph() {
        for specification in PREFIX_SPECS {
            let graph = (specification.graph)().unwrap();
            assert!(
                graph
                    .atoms
                    .iter()
                    .any(|atom| atom.radical != RadicalState::None)
            );
            let named = name_p29_ring_assembly_prefix(&graph).unwrap();
            assert_eq!(named.name, specification.name);
            let parsed = parse_p29_ring_assembly_prefix(specification.name).unwrap();
            assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
        }
    }

    #[test]
    fn unseen_polyphenyl_fragments_use_parent_numbering_before_free_valences() {
        // P-29.3.5, PDF pp. 304-305: this meta-connected parent and its
        // 1^3 free valence are reviewer-created, not a registered source
        // example. The public route must derive the prefix from topology.
        let name = "[1¹,2¹:2³,3¹-terphenyl]-1³-yl";
        let parsed = parse_generic_polyphenyl_prefix(name).unwrap();
        assert_eq!(
            name_generic_polyphenyl_prefix(&parsed.graph).unwrap().name,
            name
        );
    }

    #[test]
    fn unseen_saturated_ring_assembly_fragments_use_prime_or_composite_locants() {
        // P-29.3.5, PDF pp. 304-305: method (2) applies to ring assemblies,
        // not only to the aromatic source examples. These reviewer-made
        // fragments exercise two-component prime locants and the
        // three-component composite-locant grammar.
        for name in [
            "[1,1′-bi(cyclohexan)]-2-yl",
            "[1¹,2¹:2²,3¹-tercyclopentan]-1²-yl",
        ] {
            let parsed = parse_generic_polyphenyl_prefix(name).unwrap();
            assert_eq!(
                name_generic_polyphenyl_prefix(&parsed.graph).unwrap().name,
                name
            );
        }
    }
}
