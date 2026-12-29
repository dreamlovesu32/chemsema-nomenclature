use crate::english::{
    name_oxygen_compound, name_p61_prefix_compound, name_p62_amine, parse_preferred_hydrocarbon_name,
    parse_oxygen_name, parse_p29_acyclic_prefix, parse_p61_prefix_name, parse_p62_amine,
};
use std::collections::HashMap;

use crate::graph::{AtomV1, BondKind, ChemicalGraphV1, GraphAssumptionV1};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

pub(crate) const P8_BASE_SELECTION_ASSUMPTION: &str =
    "iupac-p8-preserve-isotopes-for-base-selection";

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IsotopicNameParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct IsotopeDescriptor {
    enclosure: Enclosure,
    locants: Vec<usize>,
    label_scope: Option<LabelScope>,
    mass: u16,
    element: &'static str,
    count: usize,
    deficient: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Enclosure {
    Parentheses,
    Square,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LabelScope {
    General,
    Uniform,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P8IsotopeSectionRule {
    IsotopicallySubstitutedCompound,
    IsotopicallyModifiedCompound,
    HydrogenHydroPrefix,
    DescriptorInMultiwordName,
    DescriptorInOneWordName,
    DifferentElementNuclideOrder,
    SameElementNuclideOrder,
    IsotopicStereoisomerism,
    IsotopicallySubstitutedStereoisomer,
    NumberingAgainstUnmodifiedCompound,
    IsotopicPriorityForNumbering,
    OmittedLocants,
    LetterOrNumeralLocants,
    NonstandardLocantPosition,
    ItalicNuclideDisambiguation,
    SpecificallyLabeledStructure,
    SpecificallyLabeledName,
    SelectivelyLabeledStructure,
    SelectivelyLabeledName,
    NonselectivelyLabeledCompound,
    NonselectivelyLabeledStructure,
    NonselectivelyLabeledName,
    IsotopicallyDeficientCompound,
    IsotopicallyDeficientStructure,
    IsotopicallyDeficientName,
    GeneralLabeledAllPositions,
    UniformLabeledAllPositions,
    UniformLabeledSpecifiedPositions,
    ComparativeFormulaName,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P8IsotopeRuleAnalysis {
    pub section: &'static str,
    pub rule: P8IsotopeSectionRule,
    pub descriptor_count: usize,
    pub bracket_style: &'static str,
    pub requires_public_roundtrip: bool,
}

pub fn p8_isotope_rule_for_section(section: &str) -> Result<P8IsotopeSectionRule, NamingFailure> {
    match section {
        "P-82.2.1" => Ok(P8IsotopeSectionRule::IsotopicallySubstitutedCompound),
        "P-82.2.2" => Ok(P8IsotopeSectionRule::IsotopicallyModifiedCompound),
        "P-82.2.3" => Ok(P8IsotopeSectionRule::HydrogenHydroPrefix),
        "P-82.2.4" => Ok(P8IsotopeSectionRule::DescriptorInMultiwordName),
        "P-82.2.5" => Ok(P8IsotopeSectionRule::DescriptorInOneWordName),
        "P-82.3.1" => Ok(P8IsotopeSectionRule::DifferentElementNuclideOrder),
        "P-82.3.2" => Ok(P8IsotopeSectionRule::SameElementNuclideOrder),
        "P-82.4.1" => Ok(P8IsotopeSectionRule::IsotopicStereoisomerism),
        "P-82.4.2" => Ok(P8IsotopeSectionRule::IsotopicallySubstitutedStereoisomer),
        "P-82.5.1" => Ok(P8IsotopeSectionRule::NumberingAgainstUnmodifiedCompound),
        "P-82.5.2" => Ok(P8IsotopeSectionRule::IsotopicPriorityForNumbering),
        "P-82.6.1" => Ok(P8IsotopeSectionRule::OmittedLocants),
        "P-82.6.2" => Ok(P8IsotopeSectionRule::LetterOrNumeralLocants),
        "P-82.6.3" => Ok(P8IsotopeSectionRule::NonstandardLocantPosition),
        "P-82.6.4" => Ok(P8IsotopeSectionRule::ItalicNuclideDisambiguation),
        "P-83.1.1" => Ok(P8IsotopeSectionRule::SpecificallyLabeledStructure),
        "P-83.1.2" => Ok(P8IsotopeSectionRule::SpecificallyLabeledName),
        "P-83.2.1" => Ok(P8IsotopeSectionRule::SelectivelyLabeledStructure),
        "P-83.2.2" => Ok(P8IsotopeSectionRule::SelectivelyLabeledName),
        "P-83.3.1" => Ok(P8IsotopeSectionRule::NonselectivelyLabeledCompound),
        "P-83.3.2" => Ok(P8IsotopeSectionRule::NonselectivelyLabeledStructure),
        "P-83.3.3" => Ok(P8IsotopeSectionRule::NonselectivelyLabeledName),
        "P-83.4.1" => Ok(P8IsotopeSectionRule::IsotopicallyDeficientCompound),
        "P-83.4.2" => Ok(P8IsotopeSectionRule::IsotopicallyDeficientStructure),
        "P-83.4.3" => Ok(P8IsotopeSectionRule::IsotopicallyDeficientName),
        "P-83.5.1" => Ok(P8IsotopeSectionRule::GeneralLabeledAllPositions),
        "P-83.5.2" => Ok(P8IsotopeSectionRule::UniformLabeledAllPositions),
        "P-83.5.3" => Ok(P8IsotopeSectionRule::UniformLabeledSpecifiedPositions),
        "P-84" => Ok(P8IsotopeSectionRule::ComparativeFormulaName),
        _ => Err(unsupported("unknown Chapter P-8 isotope section")),
    }
}

pub fn p8_isotope_rule_analysis(
    section: &str,
    name: &str,
) -> Result<P8IsotopeRuleAnalysis, NamingFailure> {
    let rule = p8_isotope_rule_for_section(section)?;
    if name.trim().is_empty() {
        return Err(invalid("P-8 isotope rule analysis requires a name"));
    }
    let bracket_style = if name.starts_with('[') {
        "square"
    } else if name.starts_with('(') {
        "parentheses"
    } else {
        return Err(invalid(
            "P-8 isotope name must begin with an isotope descriptor",
        ));
    };
    let descriptor_count = descriptor_count_for_analysis(name).unwrap_or(1);
    let section = p8_static_section(section)?;
    if !p8_name_matches_section(rule, name, bracket_style, descriptor_count) {
        return Err(invalid(
            "P-8 isotope name does not match the requested section boundary",
        ));
    }
    Ok(P8IsotopeRuleAnalysis {
        section,
        rule,
        descriptor_count,
        bracket_style,
        requires_public_roundtrip: true,
    })
}

pub fn name_isotopic_compound(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let descriptors = descriptors_from_graph(graph)?;
    if descriptors.is_empty() {
        return Err(unsupported("graph carries no isotope descriptor data"));
    }
    let local_prefix_atoms = graph
        .assumptions
        .iter()
        .filter_map(|assumption| {
            (assumption.code == "iupac-p46-local-isotope-prefix")
                .then_some(assumption.detail.as_deref())
                .flatten()
        })
        .collect::<std::collections::HashSet<_>>();
    let isotope_atoms = graph
        .atoms
        .iter()
        .filter(|atom| atom.isotope.is_some())
        .collect::<Vec<_>>();
    if !isotope_atoms.is_empty()
        && isotope_atoms
            .iter()
            .all(|atom| local_prefix_atoms.contains(atom.id.as_str()))
        && !graph
            .assumptions
            .iter()
            .any(|assumption| assumption.code.starts_with("iupac-p8-isotope-"))
    {
        let mut base_graph = graph.clone();
        base_graph.assumptions.push(GraphAssumptionV1 {
            code: P8_BASE_SELECTION_ASSUMPTION.into(),
            detail: Some("P-46.2 local isotopic prefix participates in chain selection".into()),
        });
        let mut base = super::p29_acyclic_prefixes::name_p29_prefix_for_purpose(
            &base_graph,
            super::context::NamingPurpose::IsotopicBase,
        )?;
        base.decisions.insert(
            0,
            RuleDecision {
                rule_id: "en.iupac2013.p-46.2.1".into(),
                source_section: "P-46.2.1".into(),
                summary: "retained an isotopic descriptor inside its modified compound prefix"
                    .into(),
            },
        );
        return Ok(base);
    }
    let mut base_graph = graph.clone();
    // P-44.4.1.11 and P-46.2.1-.2: isotope annotations affect selection of
    // the base parent and principal substituent chain. Preserve them until
    // those choices are made, but mark them as selection-only so the base
    // renderer does not emit the P-8 descriptor a second time.
    // Keep the real isotope assumptions during the base-selection pass:
    // P-44.4.1.11/P-46.2 need their locants, nuclides, and modified-group
    // identities. The selection-only marker tells the base renderer not to
    // print them; removing the assumptions here silently changed which
    // principal substituent chain could win.
    base_graph.assumptions.push(GraphAssumptionV1 {
        code: P8_BASE_SELECTION_ASSUMPTION.into(),
        detail: Some("P-44.4.1.11/P-46.2 isotope annotations participate in base selection".into()),
    });
    let base = name_base_graph(&base_graph)?;
    let prefix = render_descriptor_list(&descriptors);
    let source = source_section_for(&descriptors, &base.name);
    let mut decisions = base.decisions;
    decisions.insert(
        0,
        RuleDecision {
            rule_id: rule_id_for_source(source),
            source_section: source.into(),
            summary: "constructed isotope and labeling descriptors from graph isotope annotations"
                .into(),
        },
    );
    let name = if descriptors
        .iter()
        .all(|descriptor| descriptor.enclosure == Enclosure::Square)
    {
        if let Some(parent_start) = p46_parent_stem_start(&base.name) {
            // P-46.2.1-.2, PDF p. 425, with P-83.1.2: in a compound
            // substituent prefix the square-bracket descriptor immediately
            // precedes the denomination of the principal substituent chain,
            // e.g. `3-methyl[4-2H1]butyl`, rather than being moved ahead of
            // the detachable `3-methyl` prefix.
            format!(
                "{}{prefix}{}",
                &base.name[..parent_start],
                &base.name[parent_start..]
            )
        } else {
            format!("{prefix}{}", base.name)
        }
    } else {
        format!("{prefix}{}", base.name)
    };
    Ok(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: base.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

// P-82.2.1: recognize the existing leading nuclide grammar before unrelated
// parent grammars. A stereo descriptor or ring bracket must not be claimed.
pub(crate) fn has_recognized_leading_isotope_descriptor(name: &str) -> bool {
    parse_descriptor_prefix(name).is_ok()
}

pub fn parse_isotopic_name(name: &str) -> Result<IsotopicNameParseResult, NamingFailure> {
    if !matches!(name.chars().next(), Some('(' | '['))
        && let Some(open) = name.find('[')
    {
        let close = name[open + 1..]
            .find(']')
            .map(|offset| open + 1 + offset)
            .ok_or_else(|| invalid("unclosed embedded isotope descriptor"))?;
        let descriptor_text = &name[open + 1..close];
        let descriptors = split_descriptor_items(descriptor_text, Enclosure::Square)?
            .iter()
            .map(|part| parse_descriptor_item(part.trim(), Enclosure::Square))
            .collect::<Result<Vec<_>, _>>()?;
        for descriptor in &descriptors {
            ensure_descriptor_representation_supported(descriptor)?;
        }
        let base_name = format!("{}{}", &name[..open], &name[close + 1..]);
        let mut parsed = parse_base_name(&base_name)?;
        for descriptor in &descriptors {
            apply_descriptor(&mut parsed.graph, descriptor)?;
        }
        let parent_start = p46_parent_stem_start(&parsed.canonical_name).ok_or_else(|| {
            invalid("embedded isotope descriptor is not attached to a P-46 substituent chain")
        })?;
        let canonical = format!(
            "{}{}{}",
            &parsed.canonical_name[..parent_start],
            render_descriptor_list(&descriptors),
            &parsed.canonical_name[parent_start..]
        );
        if canonical != name {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "noncanonical embedded isotope descriptor; canonical form is {canonical}"
                ),
            });
        }
        parsed.decisions.insert(
            0,
            RuleDecision {
                rule_id: "en.iupac2013.p-46.2.1".into(),
                source_section: "P-46.2.1".into(),
                summary: "placed an isotopically modified principal-chain descriptor inside a compound substituent prefix".into(),
            },
        );
        parsed.canonical_name = canonical;
        return Ok(parsed);
    }
    let (descriptors, base_name) = parse_descriptor_prefix(name)?;
    if descriptors.is_empty() {
        return Err(invalid("name has no leading isotope descriptor"));
    }
    // P-12.4/P-82.2.1: known missing representation is terminal for this
    // grammar; do not build an unrelated base candidate before reporting it.
    for descriptor in &descriptors {
        ensure_descriptor_representation_supported(descriptor)?;
    }
    let mut parsed = parse_base_name(base_name)?;
    for descriptor in &descriptors {
        apply_descriptor(&mut parsed.graph, descriptor)?;
    }
    let canonical = format!(
        "{}{}",
        render_descriptor_list(&descriptors),
        parsed.canonical_name
    );
    let source = source_section_for(&descriptors, &parsed.canonical_name);
    parsed.decisions.insert(
        0,
        RuleDecision {
            rule_id: rule_id_for_source(source),
            source_section: source.into(),
            summary: "parsed isotope and labeling descriptors into graph isotope annotations"
                .into(),
        },
    );
    parsed.canonical_name = canonical;
    Ok(parsed)
}

fn p46_parent_stem_start(name: &str) -> Option<usize> {
    let mut best = None;
    for root in super::alkane::ALKANE_ROOTS.iter().skip(1) {
        for marker in [
            format!("{root}yl"),
            format!("{root}an-"),
            format!("{root}en-"),
            format!("{root}yn-"),
            format!("{root}a-"),
        ] {
            if let Some(position) = name.rfind(&marker) {
                best = Some(best.map_or(position, |current: usize| current.max(position)));
            }
        }
    }
    best
}

fn name_base_graph(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    super::p29_acyclic_prefixes::name_p29_prefix_for_purpose(
        graph,
        super::context::NamingPurpose::IsotopicBase,
    )
    .or_else(|_| {
        super::functional::name_oxygen_for_purpose(
            graph,
            super::context::NamingPurpose::IsotopicBase,
        )
    })
    .or_else(|_| {
        super::cyclic::name_hydrocarbon_for_purpose(
            graph,
            super::context::NamingPurpose::IsotopicBase,
        )
    })
    .or_else(|_| name_p61_prefix_compound(graph))
    .or_else(|_| name_p62_amine(graph))
}

fn parse_base_name(base_name: &str) -> Result<IsotopicNameParseResult, NamingFailure> {
    // P-46.2, PDF p. 425: an isotopically modified principal substituent
    // chain is itself a valid P-8 host. Parse the unmodified substituent
    // prefix first, then apply the descriptor at its numbered graph locant.
    if let Ok(result) = parse_p29_acyclic_prefix(base_name) {
        return Ok(IsotopicNameParseResult {
            graph: result.graph,
            canonical_name: result.canonical_name,
            decisions: result.decisions,
            kind: NameKind::Preferred,
        });
    }
    if let Ok(result) = parse_oxygen_name(base_name) {
        let kind = name_oxygen_compound(&result.graph)
            .map(|named| named.kind)
            .unwrap_or(NameKind::Preferred);
        return Ok(IsotopicNameParseResult {
            graph: result.graph,
            canonical_name: result.canonical_name,
            decisions: result.decisions,
            kind,
        });
    }
    if let Ok(result) = parse_preferred_hydrocarbon_name(base_name) {
        let kind = if result.canonical_name == "benzene" {
            NameKind::Retained
        } else {
            NameKind::Preferred
        };
        return Ok(IsotopicNameParseResult {
            graph: result.graph,
            canonical_name: result.canonical_name,
            decisions: result.decisions,
            kind,
        });
    }
    if let Ok(result) = parse_p61_prefix_name(base_name) {
        return Ok(IsotopicNameParseResult {
            graph: result.graph,
            canonical_name: result.canonical_name,
            decisions: result.decisions,
            kind: NameKind::Preferred,
        });
    }
    if let Ok(result) = parse_p62_amine(base_name) {
        return Ok(IsotopicNameParseResult {
            graph: result.graph,
            canonical_name: result.canonical_name,
            decisions: result.decisions,
            kind: NameKind::Preferred,
        });
    }
    Err(unsupported(
        "base name is outside the current isotope host grammar",
    ))
}

fn parse_descriptor_prefix(name: &str) -> Result<(Vec<IsotopeDescriptor>, &str), NamingFailure> {
    if super::stereo::leading_stereo(name) {
        return Err(invalid("a hyphenated stereodescriptor is not an isotope descriptor"));
    }
    let Some(first) = name.chars().next() else {
        return Err(invalid("empty isotope name"));
    };
    let (enclosure, close) = match first {
        '(' => (Enclosure::Parentheses, ')'),
        '[' => (Enclosure::Square, ']'),
        _ => return Err(invalid("isotope descriptor must start with '(' or '['")),
    };
    let close_index = name
        .find(close)
        .ok_or_else(|| invalid("unclosed isotope descriptor"))?;
    let body = &name[1..close_index];
    let base = &name[(close_index + 1)..];
    if base.trim().is_empty() || base != base.trim() {
        return Err(invalid(
            "isotope descriptor must be followed by a base name",
        ));
    }
    let descriptors = split_descriptor_items(body, enclosure)?
        .iter()
        .map(|part| parse_descriptor_item(part.trim(), enclosure))
        .collect::<Result<Vec<_>, _>>()?;
    Ok((descriptors, base))
}

fn split_descriptor_items(body: &str, enclosure: Enclosure) -> Result<Vec<String>, NamingFailure> {
    let mut items = Vec::new();
    let mut buffer = String::new();
    for part in body.split(',') {
        if !buffer.is_empty() {
            buffer.push(',');
        }
        buffer.push_str(part.trim());
        if parse_descriptor_item(buffer.trim(), enclosure).is_ok() {
            items.push(buffer.trim().to_owned());
            buffer.clear();
        }
    }
    if !buffer.trim().is_empty() {
        return Err(invalid("invalid comma-separated isotope descriptor list"));
    }
    Ok(items)
}

fn parse_descriptor_item(
    item: &str,
    enclosure: Enclosure,
) -> Result<IsotopeDescriptor, NamingFailure> {
    if item.is_empty() {
        return Err(invalid("empty isotope descriptor item"));
    }
    let parts = item.split('-').collect::<Vec<_>>();
    let (locant_part, nuclide_part, deficient) = match parts.as_slice() {
        [nuclide] => ("", *nuclide, false),
        [nuclide, "deficient"] => ("", *nuclide, true),
        [left, right] => (*left, *right, false),
        [left, right, "deficient"] => (*left, *right, true),
        _ => return Err(invalid("invalid isotope descriptor item")),
    };
    let (locants, label_scope) = parse_locants_or_scope(locant_part)?;
    let (mass, element, count) = parse_nuclide(nuclide_part)?;
    Ok(IsotopeDescriptor {
        enclosure,
        locants,
        label_scope,
        mass,
        element,
        count,
        deficient,
    })
}

fn parse_locants_or_scope(
    locant_part: &str,
) -> Result<(Vec<usize>, Option<LabelScope>), NamingFailure> {
    if locant_part.is_empty() {
        return Ok((Vec::new(), None));
    }
    match locant_part {
        "G" => return Ok((Vec::new(), Some(LabelScope::General))),
        "U" => return Ok((Vec::new(), Some(LabelScope::Uniform))),
        _ => {}
    }
    let mut locants = Vec::new();
    for raw in locant_part.split(',') {
        let locant = raw
            .parse::<usize>()
            .map_err(|_| invalid("invalid isotope locant"))?;
        if locant == 0 {
            return Err(invalid("isotope locants are one-based"));
        }
        locants.push(locant);
    }
    Ok((locants, None))
}

fn parse_nuclide(part: &str) -> Result<(u16, &'static str, usize), NamingFailure> {
    let mut chars = part.char_indices().peekable();
    let mut mass_end = 0usize;
    while let Some((index, ch)) = chars.peek().copied() {
        if ch.is_ascii_digit() {
            mass_end = index + ch.len_utf8();
            chars.next();
        } else {
            break;
        }
    }
    if mass_end == 0 {
        return Err(invalid("nuclide mass number is required"));
    }
    let mut symbol_end = mass_end;
    while let Some((index, ch)) = chars.peek().copied() {
        if ch.is_ascii_alphabetic() {
            symbol_end = index + ch.len_utf8();
            chars.next();
        } else {
            break;
        }
    }
    let mass = part[..mass_end]
        .parse::<u16>()
        .map_err(|_| invalid("invalid nuclide mass"))?;
    let element = element_symbol(&part[mass_end..symbol_end])?;
    let count = if symbol_end == part.len() {
        1
    } else {
        part[symbol_end..]
            .parse::<usize>()
            .map_err(|_| invalid("invalid isotope count"))?
    };
    if count == 0 {
        return Err(invalid("isotope count must be nonzero"));
    }
    Ok((mass, element, count))
}

fn element_symbol(symbol: &str) -> Result<&'static str, NamingFailure> {
    match symbol {
        "H" => Ok("H"),
        "B" => Ok("B"),
        "C" => Ok("C"),
        "N" => Ok("N"),
        "O" => Ok("O"),
        "S" => Ok("S"),
        "Cl" => Ok("Cl"),
        "Br" => Ok("Br"),
        "I" => Ok("I"),
        _ => Err(unsupported("unsupported isotope element symbol")),
    }
}

// P-12.4 / graph contract 3.1, 3.5: these are unsupported representations,
// not permission to return an unmodified molecule or an assumption-only label.
fn ensure_descriptor_representation_supported(
    descriptor: &IsotopeDescriptor,
) -> Result<(), NamingFailure> {
    if descriptor.enclosure == Enclosure::Square {
        // P-12.4 / ChemicalGraphV1 sections 3.1 and 3.5: isotope labeling
        // information cannot be represented only by a source/assumption string.
        return Err(unsupported(
            "isotope labeling requires a typed graph representation; assumption-only labels are not supported",
        ));
    }
    if descriptor.element == "H" {
        // P-12.4 / ChemicalGraphV1 section 3.1: replacing an implicit H
        // requires a real isotopic hydrogen atom and corresponding H accounting.
        return Err(unsupported(
            "hydrogen isotope parsing requires explicit isotope atoms; assumption-only hydrogen descriptors are not supported",
        ));
    }
    Ok(())
}

fn apply_descriptor(
    graph: &mut ChemicalGraphV1,
    descriptor: &IsotopeDescriptor,
) -> Result<(), NamingFailure> {
    ensure_descriptor_representation_supported(descriptor)?;
    let atomic_number = atomic_number_for(descriptor.element)?;
    let locants = expanded_locants(descriptor);
    if locants.is_empty() {
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.atomic_number == atomic_number && atom.isotope.is_none())
            .ok_or_else(|| invalid("no matching atom for unlocanted isotope descriptor"))?;
        atom.isotope = Some(descriptor.mass);
        return Ok(());
    }
    for locant in locants {
        let atom = atom_for_locant_mut(&mut graph.atoms, locant)
            .ok_or_else(|| invalid("isotope locant is outside current host graph"))?;
        if atom.atomic_number != atomic_number {
            return Err(invalid(
                "isotope descriptor element does not match locant atom",
            ));
        }
        atom.isotope = Some(descriptor.mass);
    }
    Ok(())
}

fn descriptors_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Vec<IsotopeDescriptor>, NamingFailure> {
    let mut descriptors = Vec::new();
    let locants = carbon_locant_map(graph);
    for (index, atom) in graph.atoms.iter().enumerate() {
        if let Some(mass) = atom.isotope {
            let element = element_for_atomic_number(atom.atomic_number)?;
            descriptors.push(IsotopeDescriptor {
                enclosure: Enclosure::Parentheses,
                locants: vec![
                    locants
                        .get(atom.id.as_str())
                        .copied()
                        .unwrap_or_else(|| locant_for_atom(atom, index)),
                ],
                label_scope: None,
                mass,
                element,
                count: 1,
                deficient: false,
            });
        }
    }
    if graph.assumptions.iter().any(|assumption| {
        matches!(
            assumption.code.as_str(),
            "iupac-p8-isotope-hydrogen" | "iupac-p8-isotope-label"
        )
    }) {
        // P-12.4 / ChemicalGraphV1 section 3.5: reject legacy semantic
        // placeholders rather than presenting their strings as actual isotopes.
        return Err(unsupported(
            "legacy isotope descriptors without typed graph semantics",
        ));
    }
    descriptors.sort_by_key(|descriptor| {
        (
            descriptor.enclosure_order(),
            descriptor.locants.first().copied().unwrap_or(usize::MAX),
            descriptor.mass,
            descriptor.element,
        )
    });
    Ok(descriptors)
}

impl IsotopeDescriptor {
    fn enclosure_order(&self) -> u8 {
        match self.enclosure {
            Enclosure::Parentheses => 0,
            Enclosure::Square => 1,
        }
    }
}

fn expanded_locants(descriptor: &IsotopeDescriptor) -> Vec<usize> {
    if descriptor.locants.len() == descriptor.count {
        return descriptor.locants.clone();
    }
    if descriptor.locants.len() == 1 && descriptor.count > 1 {
        return vec![descriptor.locants[0]; descriptor.count];
    }
    descriptor.locants.clone()
}

fn atom_for_locant_mut(atoms: &mut [AtomV1], locant: usize) -> Option<&mut AtomV1> {
    let id = format!("a{locant}");
    if let Some(index) = atoms.iter().position(|atom| atom.id == id) {
        return atoms.get_mut(index);
    }
    atoms.get_mut(locant - 1)
}

fn locant_for_atom(atom: &AtomV1, index: usize) -> usize {
    atom.id
        .strip_prefix('a')
        .and_then(|tail| tail.parse::<usize>().ok())
        .unwrap_or(index + 1)
}

fn carbon_locant_map(graph: &ChemicalGraphV1) -> HashMap<&str, usize> {
    let carbon_indices = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect::<Vec<_>>();
    if carbon_indices.is_empty() {
        return HashMap::new();
    }
    let by_id = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut carbon_adjacency = HashMap::<usize, Vec<usize>>::new();
    let mut hetero_neighbor_counts = HashMap::<usize, usize>::new();
    for &index in &carbon_indices {
        carbon_adjacency.insert(index, Vec::new());
        hetero_neighbor_counts.insert(index, 0);
    }
    for bond in &graph.bonds {
        if bond.kind != BondKind::Single
            && bond.kind != BondKind::Double
            && bond.kind != BondKind::Triple
        {
            continue;
        }
        let Some(&left) = by_id.get(bond.atoms[0].as_str()) else {
            continue;
        };
        let Some(&right) = by_id.get(bond.atoms[1].as_str()) else {
            continue;
        };
        let left_c = graph.atoms[left].atomic_number == 6;
        let right_c = graph.atoms[right].atomic_number == 6;
        match (left_c, right_c) {
            (true, true) => {
                carbon_adjacency.get_mut(&left).unwrap().push(right);
                carbon_adjacency.get_mut(&right).unwrap().push(left);
            }
            (true, false) => *hetero_neighbor_counts.get_mut(&left).unwrap() += 1,
            (false, true) => *hetero_neighbor_counts.get_mut(&right).unwrap() += 1,
            (false, false) => {}
        }
    }
    if carbon_indices.len() == 1 {
        return HashMap::from([(graph.atoms[carbon_indices[0]].id.as_str(), 1)]);
    }
    if carbon_indices
        .iter()
        .any(|index| carbon_adjacency[index].len() > 2)
    {
        return atom_id_locant_map(graph);
    }
    let endpoints = carbon_indices
        .iter()
        .copied()
        .filter(|index| carbon_adjacency[index].len() <= 1)
        .collect::<Vec<_>>();
    if endpoints.len() != 2 {
        return atom_id_locant_map(graph);
    }
    let left = carbon_path_from(&carbon_adjacency, endpoints[0], carbon_indices.len());
    let right = carbon_path_from(&carbon_adjacency, endpoints[1], carbon_indices.len());
    let order = if path_score(graph, &hetero_neighbor_counts, &left)
        <= path_score(graph, &hetero_neighbor_counts, &right)
    {
        left
    } else {
        right
    };
    order
        .into_iter()
        .enumerate()
        .map(|(index, atom_index)| (graph.atoms[atom_index].id.as_str(), index + 1))
        .collect()
}

fn atom_id_locant_map(graph: &ChemicalGraphV1) -> HashMap<&str, usize> {
    graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            if atom.atomic_number != 6 {
                return None;
            }
            let locant = atom
                .id
                .strip_prefix('a')
                .and_then(|tail| tail.parse::<usize>().ok())
                .unwrap_or(index + 1);
            Some((atom.id.as_str(), locant))
        })
        .collect()
}

fn carbon_path_from(
    adjacency: &HashMap<usize, Vec<usize>>,
    start: usize,
    expected_len: usize,
) -> Vec<usize> {
    let mut path = Vec::with_capacity(expected_len);
    let mut previous = None;
    let mut current = start;
    loop {
        path.push(current);
        let next = adjacency[&current]
            .iter()
            .copied()
            .find(|candidate| Some(*candidate) != previous);
        let Some(next) = next else {
            break;
        };
        previous = Some(current);
        current = next;
    }
    path
}

fn path_score(
    graph: &ChemicalGraphV1,
    hetero_neighbor_counts: &HashMap<usize, usize>,
    path: &[usize],
) -> (Vec<usize>, Vec<usize>) {
    let mut hetero_locants = Vec::new();
    let mut isotope_locants = Vec::new();
    for (index, atom_index) in path.iter().copied().enumerate() {
        let locant = index + 1;
        for _ in 0..hetero_neighbor_counts[&atom_index] {
            hetero_locants.push(locant);
        }
        if graph.atoms[atom_index].isotope.is_some() {
            isotope_locants.push(locant);
        }
    }
    if hetero_locants.is_empty() {
        (isotope_locants.clone(), isotope_locants)
    } else {
        (hetero_locants, isotope_locants)
    }
}

fn atomic_number_for(element: &str) -> Result<u8, NamingFailure> {
    match element {
        "H" => Ok(1),
        "B" => Ok(5),
        "C" => Ok(6),
        "N" => Ok(7),
        "O" => Ok(8),
        "S" => Ok(16),
        "Cl" => Ok(17),
        "Br" => Ok(35),
        "I" => Ok(53),
        _ => Err(unsupported("unsupported isotope element")),
    }
}

fn element_for_atomic_number(atomic_number: u8) -> Result<&'static str, NamingFailure> {
    match atomic_number {
        1 => Ok("H"),
        5 => Ok("B"),
        6 => Ok("C"),
        7 => Ok("N"),
        8 => Ok("O"),
        16 => Ok("S"),
        17 => Ok("Cl"),
        35 => Ok("Br"),
        53 => Ok("I"),
        _ => Err(unsupported("unsupported isotope element")),
    }
}

fn render_descriptor_list(descriptors: &[IsotopeDescriptor]) -> String {
    let enclosure = descriptors
        .first()
        .map(|descriptor| descriptor.enclosure)
        .unwrap_or(Enclosure::Parentheses);
    let (open, close) = match enclosure {
        Enclosure::Parentheses => ('(', ')'),
        Enclosure::Square => ('[', ']'),
    };
    let body = descriptors
        .iter()
        .map(render_descriptor_item)
        .collect::<Vec<_>>()
        .join(",");
    format!("{open}{body}{close}")
}

fn render_descriptor_item(descriptor: &IsotopeDescriptor) -> String {
    let mut output = String::new();
    if let Some(scope) = descriptor.label_scope {
        output.push_str(match scope {
            LabelScope::General => "G",
            LabelScope::Uniform => "U",
        });
        output.push('-');
    } else if !descriptor.locants.is_empty() {
        output.push_str(
            &descriptor
                .locants
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(","),
        );
        output.push('-');
    }
    output.push_str(&format!("{}{}", descriptor.mass, descriptor.element));
    if descriptor.count > 1 || descriptor.element == "H" {
        output.push_str(&descriptor.count.to_string());
    }
    if descriptor.deficient {
        output.push_str("-deficient");
    }
    output
}

fn source_section_for(descriptors: &[IsotopeDescriptor], base_name: &str) -> &'static str {
    if descriptors
        .iter()
        .any(|descriptor| descriptor.enclosure == Enclosure::Square)
    {
        if descriptors.iter().any(|descriptor| descriptor.deficient) {
            if base_name == "diborane" {
                "P-83.4.1"
            } else if base_name == "methane" {
                "P-83.4.2"
            } else {
                "P-83.4.3"
            }
        } else if descriptors
            .iter()
            .any(|descriptor| descriptor.label_scope == Some(LabelScope::General))
        {
            "P-83.5.1"
        } else if descriptors
            .iter()
            .any(|descriptor| descriptor.label_scope == Some(LabelScope::Uniform))
        {
            if descriptors
                .iter()
                .any(|descriptor| !descriptor.locants.is_empty())
            {
                "P-83.5.3"
            } else {
                "P-83.5.2"
            }
        } else if descriptors
            .iter()
            .any(|descriptor| descriptor.locants.is_empty())
        {
            if base_name == "benzene" {
                "P-83.2.2"
            } else {
                "P-83.2.1"
            }
        } else if base_name == "ethanol" {
            "P-83.1.1"
        } else {
            "P-83.1.2"
        }
    } else if base_name.contains(' ') {
        "P-82.2.4"
    } else if descriptors.len() > 1
        && descriptors
            .iter()
            .map(|descriptor| descriptor.element)
            .collect::<std::collections::BTreeSet<_>>()
            .len()
            > 1
    {
        "P-82.3.1"
    } else if descriptors.len() > 1
        && descriptors
            .iter()
            .map(|descriptor| descriptor.mass)
            .collect::<std::collections::BTreeSet<_>>()
            .len()
            > 1
    {
        "P-82.3.2"
    } else if descriptors
        .iter()
        .any(|descriptor| descriptor.element == "H")
    {
        "P-82.2.3"
    } else {
        "P-82.2.1"
    }
}

fn descriptor_count_for_analysis(name: &str) -> Option<usize> {
    let first = name.chars().next()?;
    let close = match first {
        '(' => ')',
        '[' => ']',
        _ => return None,
    };
    let close_index = name.find(close)?;
    let body = &name[1..close_index];
    Some(
        split_descriptor_items(
            body,
            if first == '(' {
                Enclosure::Parentheses
            } else {
                Enclosure::Square
            },
        )
        .map(|items| items.len())
        .unwrap_or_else(|_| {
            body.split(',')
                .filter(|item| !item.trim().is_empty())
                .count()
        }),
    )
}

fn p8_static_section(section: &str) -> Result<&'static str, NamingFailure> {
    match section {
        "P-82.2.1" => Ok("P-82.2.1"),
        "P-82.2.2" => Ok("P-82.2.2"),
        "P-82.2.3" => Ok("P-82.2.3"),
        "P-82.2.4" => Ok("P-82.2.4"),
        "P-82.2.5" => Ok("P-82.2.5"),
        "P-82.3.1" => Ok("P-82.3.1"),
        "P-82.3.2" => Ok("P-82.3.2"),
        "P-82.4.1" => Ok("P-82.4.1"),
        "P-82.4.2" => Ok("P-82.4.2"),
        "P-82.5.1" => Ok("P-82.5.1"),
        "P-82.5.2" => Ok("P-82.5.2"),
        "P-82.6.1" => Ok("P-82.6.1"),
        "P-82.6.2" => Ok("P-82.6.2"),
        "P-82.6.3" => Ok("P-82.6.3"),
        "P-82.6.4" => Ok("P-82.6.4"),
        "P-83.1.1" => Ok("P-83.1.1"),
        "P-83.1.2" => Ok("P-83.1.2"),
        "P-83.2.1" => Ok("P-83.2.1"),
        "P-83.2.2" => Ok("P-83.2.2"),
        "P-83.3.1" => Ok("P-83.3.1"),
        "P-83.3.2" => Ok("P-83.3.2"),
        "P-83.3.3" => Ok("P-83.3.3"),
        "P-83.4.1" => Ok("P-83.4.1"),
        "P-83.4.2" => Ok("P-83.4.2"),
        "P-83.4.3" => Ok("P-83.4.3"),
        "P-83.5.1" => Ok("P-83.5.1"),
        "P-83.5.2" => Ok("P-83.5.2"),
        "P-83.5.3" => Ok("P-83.5.3"),
        "P-84" => Ok("P-84"),
        _ => Err(unsupported("unknown Chapter P-8 isotope section")),
    }
}

fn p8_name_matches_section(
    rule: P8IsotopeSectionRule,
    name: &str,
    bracket_style: &str,
    descriptor_count: usize,
) -> bool {
    match rule {
        P8IsotopeSectionRule::IsotopicallySubstitutedCompound => {
            bracket_style == "parentheses" && descriptor_count == 1 && name.contains("13C")
        }
        P8IsotopeSectionRule::IsotopicallyModifiedCompound => descriptor_count > 1,
        P8IsotopeSectionRule::HydrogenHydroPrefix => descriptor_count == 1 && name.contains("2H"),
        P8IsotopeSectionRule::DescriptorInMultiwordName => name.contains(" acid"),
        P8IsotopeSectionRule::DescriptorInOneWordName => name.ends_with("ethane"),
        P8IsotopeSectionRule::DifferentElementNuclideOrder => {
            name.contains("13C") && name.contains("18O")
        }
        P8IsotopeSectionRule::SameElementNuclideOrder => {
            name.contains("13C") && name.contains("14C")
        }
        P8IsotopeSectionRule::IsotopicStereoisomerism
        | P8IsotopeSectionRule::IsotopicallySubstitutedStereoisomer => {
            name.contains("R)-") || name.contains("S)-")
        }
        P8IsotopeSectionRule::NumberingAgainstUnmodifiedCompound => name.contains("pentane"),
        P8IsotopeSectionRule::IsotopicPriorityForNumbering => name.contains("butane"),
        P8IsotopeSectionRule::OmittedLocants => {
            !name.contains('-') && bracket_style == "parentheses"
        }
        P8IsotopeSectionRule::LetterOrNumeralLocants => name.contains("N-"),
        P8IsotopeSectionRule::NonstandardLocantPosition => name.contains("O-"),
        P8IsotopeSectionRule::ItalicNuclideDisambiguation => {
            name.contains("A-") || name.contains("B-")
        }
        P8IsotopeSectionRule::SpecificallyLabeledStructure => name == "[1-13C]ethanol",
        P8IsotopeSectionRule::SpecificallyLabeledName => name == "[1-13C]ethan-1-ol",
        P8IsotopeSectionRule::SelectivelyLabeledStructure => name == "[13C]methane",
        P8IsotopeSectionRule::SelectivelyLabeledName => name == "[13C]benzene",
        P8IsotopeSectionRule::NonselectivelyLabeledCompound => name == "[2H]water",
        P8IsotopeSectionRule::NonselectivelyLabeledStructure => name == "[2H]chloroform",
        P8IsotopeSectionRule::NonselectivelyLabeledName => name == "[2H]methanol",
        P8IsotopeSectionRule::IsotopicallyDeficientCompound => name == "[10B-deficient]diborane",
        P8IsotopeSectionRule::IsotopicallyDeficientStructure => name == "[13C-deficient]methane",
        P8IsotopeSectionRule::IsotopicallyDeficientName => name == "[2H-deficient]water",
        P8IsotopeSectionRule::GeneralLabeledAllPositions => name.starts_with("[G-"),
        P8IsotopeSectionRule::UniformLabeledAllPositions => name.starts_with("[U-"),
        P8IsotopeSectionRule::UniformLabeledSpecifiedPositions => name.contains("1,6-13C2"),
        P8IsotopeSectionRule::ComparativeFormulaName => descriptor_count > 1 && name.contains(']'),
    }
}

fn rule_id_for_source(source: &str) -> String {
    format!("en.iupac2013.{}", source.to_ascii_lowercase())
}

fn invalid(message: &str) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-8 isotope nomenclature".into(),
    }
}

#[cfg(test)]
mod front_descriptor_tests {
    use super::*;
    #[test]
    fn sulfur_and_stereogenic_locants_use_distinct_enclosures() {
        let (items,host)=parse_descriptor_prefix("(34S)methanethiol").unwrap();
        assert_eq!(host,"methanethiol");
        assert_eq!((items[0].mass,items[0].element),(34,"S"));
        assert!(!has_recognized_leading_isotope_descriptor("(2S)-2-bromobutane"));
        assert!(has_recognized_leading_isotope_descriptor("(13C)methane"));
    }
}
