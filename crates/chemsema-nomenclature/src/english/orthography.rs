//! Executable English name-writing rules from Blue Book P-16.

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultiplicativeStyle {
    Basic,
    Complex,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultipliedComponent {
    FunctionalOrCumulativeSuffix,
    SimpleSubstituent { has_locants: bool },
    SkeletalReplacementPrefix,
    RetainedOrSystematicComponent,
    SimpleFunctionalModifier,
    SimpleBeginningWithMultiplicativePrefix,
    SimpleBeginningWithDec,
    FunctionalizedParentWithLocants,
    SimpleContainingBrackets,
    CompoundOrComplexPrefix,
    ThioicOrDithioicSuffix,
    MultipleCumulativeSuffix,
    SubstitutedFunctionalModifier,
    SubstitutedParentCompound,
    AmbiguousMononuclearGroup,
    RetainedDivalentGroup,
    ReplacementNameComponent,
    FusionNameComponent,
    BeginsWithDi,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpaceContext {
    AcidOrSalt,
    FunctionalClass,
    FunctionalModifier,
    AdditiveName,
    SubstitutiveName,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Enclosure {
    Round,
    Square,
    Curly,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EnclosureContext {
    CompoundOrComplexPrefix,
    MultipliedByBisTris,
    MultipliedParentOrPrefix,
    SeparateLocantDomains,
    LaterParentHydrideSubstituent,
    UniquelySubstitutableParent,
    ParentHydrideBearingPrefix,
    MultiSubstituentAmine,
    CompoundLocant,
    AddedHydrogenStereoOrIsotope,
    FunctionalReplacementClarifier,
    MultiparentSystem,
    AmbiguityAvoidingBisTrisTerm,
    LinearFormulaBranch,
    RadicalIonDotsAndCharges,
    FusionBridgeSpiroOrRingAssembly,
    ComponentStructuralLocants,
    AnnuleneOrFullereneSize,
    PrefixContainingParentheses,
    IsotopeDescriptor,
    FormulaRepeatCount,
    PrefixContainingSquareAndRound,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NestingMarkRole {
    AddedIndicatedHydrogen,
    IntegralFusionSpiroAssemblyOrVonBaeyer,
    CompoundOrPhaneLocant,
    Stereochemistry,
    SpecificIsotope,
    MulticenterBonding,
    OrdinaryEnclosure,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TextStyle {
    Roman,
    Italic,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StyledToken {
    pub text: String,
    pub style: TextStyle,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StyledText {
    pub segments: Vec<StyledToken>,
}

impl StyledText {
    pub fn plain_text(&self) -> String {
        self.segments
            .iter()
            .map(|segment| segment.text.as_str())
            .collect()
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VowelJunction {
    ParentHydrideOrUnsaturationEnding,
    HantzschWidmanAPrefix,
    MultiplicativePrefixBeforeAOrO,
    ElementAPrefixInRepeatingUnit,
    FunctionalReplacementInfix,
    BenzoBeforeVowelInitialHeterocycle,
    ConjunctiveName,
    SkeletalReplacementPrefix,
    HomogeneousAcyclicHeterohydride,
    MultiplicativeParentCompound,
    MultiplicativePrefixBeforeSubstituent,
    CompoundOrComplexPrefix,
    FusionAttachedComponent,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NitrogenLocantClass {
    HydrazideImidamideOrHydrazonamide,
    SymmetricPolyfunctional,
    OtherOrNonsymmetric,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NitrogenLocant {
    pub class: NitrogenLocantClass,
    pub parent_position: Option<usize>,
    pub primes: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ChalcogenLocant {
    pub symbol: String,
    pub parent_position: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OtherPrimeContext {
    Fusion,
    FullereneFusion,
    NaturalProductFusion,
}

pub fn normalize_element_spelling(value: &str) -> Result<&str, String> {
    match value {
        "sulfur" | "aluminium" | "caesium" => Ok(value),
        "sulphur" => Err("P-16.1 requires sulfur, not sulphur".into()),
        "aluminum" => Err("P-16.1 requires aluminium, not aluminum".into()),
        "cesium" => Err("P-16.1 requires caesium, not cesium".into()),
        _ => Ok(value),
    }
}

pub fn validate_initial_case(name: &str, sentence_initial: bool) -> Result<(), String> {
    let first = name.chars().find(|character| character.is_alphabetic());
    if !sentence_initial && first.is_some_and(char::is_uppercase) {
        return Err(
            "P-16.0 organic names are not proper nouns and use a lower-case initial".into(),
        );
    }
    Ok(())
}

pub fn comma_separated<T: ToString>(items: &[T]) -> Result<String, String> {
    if items.is_empty() {
        return Err("P-16.2.1 requires at least one locant or descriptor".into());
    }
    Ok(items
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(","))
}

pub fn full_stop_separated(numbers: &[usize]) -> Result<String, String> {
    if numbers.len() < 2 {
        return Err("P-16.2.2 bridge or spiro-chain descriptors require multiple lengths".into());
    }
    Ok(numbers
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join("."))
}

pub fn related_locant_sets(groups: &[Vec<String>]) -> Result<String, String> {
    if groups.is_empty() || groups.iter().any(Vec::is_empty) {
        return Err("P-16.2.3 locant groups must be nonempty".into());
    }
    let rendered: Vec<String> = groups.iter().map(|group| group.join(":")).collect();
    Ok(rendered.join(";"))
}

pub fn locanted_fragment(locants: &str, fragment: &str) -> Result<String, String> {
    if locants.is_empty() || fragment.is_empty() {
        return Err("P-16.2.4 requires locants and a name fragment".into());
    }
    Ok(format!("{locants}-{fragment}"))
}

pub fn fusion_descriptor(numbers: &str, letters: &str) -> Result<String, String> {
    if numbers.is_empty() || letters.is_empty() {
        return Err("P-16.2.4.3 requires both halves of a fusion descriptor".into());
    }
    Ok(format!("{numbers}-{letters}"))
}

pub fn stereodescriptor(descriptor: &str, name: &str) -> Result<String, String> {
    if descriptor.is_empty() || name.is_empty() {
        return Err("P-16.2.4.4 requires a descriptor and name".into());
    }
    Ok(format!("({descriptor})-{name}"))
}

pub fn adduct_name(components: &[&str]) -> Result<String, String> {
    if components.len() < 2 || components.iter().any(|component| component.is_empty()) {
        return Err("P-16.2.4.5 adducts require at least two named components".into());
    }
    Ok(components.join("—"))
}

pub fn spaced_components(context: SpaceContext, components: &[&str]) -> Result<String, String> {
    if components.is_empty() || components.iter().any(|component| component.is_empty()) {
        return Err("P-16.2.5 name components must be nonempty".into());
    }
    if context == SpaceContext::SubstitutiveName && components.len() > 1 {
        return Err("P-16.2.5 substitutive names are continuous and do not insert spaces".into());
    }
    Ok(components.join(" "))
}

pub fn multiplicative_style(component: MultipliedComponent) -> MultiplicativeStyle {
    match component {
        MultipliedComponent::FunctionalOrCumulativeSuffix
        | MultipliedComponent::SimpleSubstituent { .. }
        | MultipliedComponent::SkeletalReplacementPrefix
        | MultipliedComponent::RetainedOrSystematicComponent
        | MultipliedComponent::SimpleFunctionalModifier
        | MultipliedComponent::SimpleBeginningWithMultiplicativePrefix
        | MultipliedComponent::SimpleBeginningWithDec
        | MultipliedComponent::FunctionalizedParentWithLocants
        | MultipliedComponent::SimpleContainingBrackets => MultiplicativeStyle::Basic,
        _ => MultiplicativeStyle::Complex,
    }
}

pub fn requires_parentheses(component: MultipliedComponent) -> bool {
    match component {
        MultipliedComponent::SimpleSubstituent { has_locants } => has_locants,
        MultipliedComponent::SimpleBeginningWithMultiplicativePrefix
        | MultipliedComponent::SimpleBeginningWithDec
        | MultipliedComponent::FunctionalizedParentWithLocants
        | MultipliedComponent::SimpleContainingBrackets
        | MultipliedComponent::CompoundOrComplexPrefix
        | MultipliedComponent::ThioicOrDithioicSuffix
        | MultipliedComponent::MultipleCumulativeSuffix
        | MultipliedComponent::SubstitutedFunctionalModifier
        | MultipliedComponent::SubstitutedParentCompound
        | MultipliedComponent::AmbiguousMononuclearGroup
        | MultipliedComponent::RetainedDivalentGroup
        | MultipliedComponent::ReplacementNameComponent
        | MultipliedComponent::FusionNameComponent
        | MultipliedComponent::BeginsWithDi => true,
        _ => false,
    }
}

pub fn basic_multiplicative_prefix(count: usize) -> Option<&'static str> {
    [
        "",
        "mono",
        "di",
        "tri",
        "tetra",
        "penta",
        "hexa",
        "hepta",
        "octa",
        "nona",
        "deca",
        "undeca",
        "dodeca",
        "trideca",
        "tetradeca",
        "pentadeca",
        "hexadeca",
        "heptadeca",
        "octadeca",
        "nonadeca",
        "icosa",
    ]
    .get(count)
    .copied()
}

pub fn complex_multiplicative_prefix(count: usize) -> Option<&'static str> {
    [
        "",
        "",
        "bis",
        "tris",
        "tetrakis",
        "pentakis",
        "hexakis",
        "heptakis",
        "octakis",
        "nonakis",
        "decakis",
        "undecakis",
        "dodecakis",
        "tridecakis",
        "tetradecakis",
        "pentadecakis",
        "hexadecakis",
        "heptadecakis",
        "octadecakis",
        "nonadecakis",
        "icosakis",
    ]
    .get(count)
    .copied()
}

pub fn multiply_component(
    count: usize,
    component: &str,
    kind: MultipliedComponent,
) -> Result<String, String> {
    if count < 2 || component.is_empty() {
        return Err(
            "P-16.3 multiplication requires at least two identical nonempty components".into(),
        );
    }
    let style = multiplicative_style(kind);
    let prefix = match style {
        MultiplicativeStyle::Basic => basic_multiplicative_prefix(count),
        MultiplicativeStyle::Complex => complex_multiplicative_prefix(count),
    }
    .ok_or("multiplicity is outside the implemented systematic numerical table")?;
    if requires_parentheses(kind) {
        Ok(format!("{prefix}({component})"))
    } else {
        Ok(format!("{prefix}{component}"))
    }
}

pub fn ring_assembly_prefix(count: usize) -> Option<&'static str> {
    [
        "", "", "bi", "ter", "quater", "quinque", "sexi", "septi", "octi", "novi", "deci",
    ]
    .get(count)
    .copied()
}

pub fn mono_prefix(characteristic_group_modified: bool) -> Option<&'static str> {
    characteristic_group_modified.then_some("mono")
}

pub fn validate_numerical_term(term: &str, iupac_name: bool) -> Result<(), String> {
    if iupac_name && term == "sesqui" {
        return Err("P-16.4.3 sesqui is descriptive and not an IUPAC numerical prefix".into());
    }
    if term.ends_with("kis") && term.starts_with("mono") {
        return Err("P-16.4.2 mono is never combined with the ending kis".into());
    }
    Ok(())
}

pub fn enclosure_for(context: EnclosureContext) -> Enclosure {
    match context {
        EnclosureContext::FusionBridgeSpiroOrRingAssembly
        | EnclosureContext::ComponentStructuralLocants
        | EnclosureContext::AnnuleneOrFullereneSize
        | EnclosureContext::PrefixContainingParentheses
        | EnclosureContext::IsotopeDescriptor
        | EnclosureContext::FormulaRepeatCount => Enclosure::Square,
        EnclosureContext::PrefixContainingSquareAndRound => Enclosure::Curly,
        _ => Enclosure::Round,
    }
}

pub fn nesting_enclosure(depth_from_inner: usize) -> Enclosure {
    match depth_from_inner % 3 {
        0 => Enclosure::Round,
        1 => Enclosure::Square,
        _ => Enclosure::Curly,
    }
}

pub fn counts_for_nesting(role: NestingMarkRole) -> bool {
    !matches!(
        role,
        NestingMarkRole::AddedIndicatedHydrogen
            | NestingMarkRole::IntegralFusionSpiroAssemblyOrVonBaeyer
    )
}

pub fn enclose(value: &str, enclosure: Enclosure) -> Result<String, String> {
    if value.is_empty() {
        return Err("P-16.5 enclosing marks require nonempty content".into());
    }
    let (open, close) = match enclosure {
        Enclosure::Round => ('(', ')'),
        Enclosure::Square => ('[', ']'),
        Enclosure::Curly => ('{', '}'),
    };
    Ok(format!("{open}{value}{close}"))
}

pub fn nested_enclose(value: &str, levels: usize) -> Result<String, String> {
    if levels == 0 {
        return Ok(value.into());
    }
    let mut output = value.to_owned();
    for depth in 0..levels {
        output = enclose(&output, nesting_enclosure(depth))?;
    }
    Ok(output)
}

pub fn validate_balanced_enclosures(value: &str) -> Result<(), String> {
    let mut stack = Vec::new();
    for character in value.chars() {
        match character {
            '(' | '[' | '{' => stack.push(character),
            ')' | ']' | '}' => {
                let open = stack.pop().ok_or("closing enclosure has no opener")?;
                if !matches!((open, character), ('(', ')') | ('[', ']') | ('{', '}')) {
                    return Err("mismatched enclosing marks".into());
                }
            }
            _ => {}
        }
    }
    if stack.is_empty() {
        Ok(())
    } else {
        Err("unclosed enclosing mark".into())
    }
}

pub fn fusion_site_letter(value: char) -> Result<StyledToken, String> {
    if !value.is_ascii_lowercase() {
        return Err("P-16.6.1 fusion-site descriptors use lower-case italic letters".into());
    }
    Ok(StyledToken {
        text: value.to_string(),
        style: TextStyle::Italic,
    })
}

pub fn benzene_relative_descriptor(value: char, preferred: bool) -> Result<StyledToken, String> {
    if !matches!(value, 'o' | 'm' | 'p') {
        return Err("benzene relative descriptor must be o, m, or p".into());
    }
    if preferred {
        return Err(
            "P-16.6.1 strongly discourages o/m/p and excludes them from preferred names".into(),
        );
    }
    Ok(StyledToken {
        text: value.to_string(),
        style: TextStyle::Italic,
    })
}

/// P-16.6.2 element symbols used as attachment locants are semantic italic tokens.
pub fn element_attachment_locant(symbol: &str) -> Result<StyledToken, String> {
    if !super::fundamentals::is_element_symbol(symbol) {
        return Err("P-16.6.2 attachment locant must be an element symbol".into());
    }
    Ok(StyledToken {
        text: symbol.into(),
        style: TextStyle::Italic,
    })
}

/// P-16.6.3 indicated/added hydrogen keeps the locant Roman and H italic.
pub fn indicated_hydrogen(locant: Option<&str>) -> Result<StyledText, String> {
    if locant.is_some_and(str::is_empty) {
        return Err("P-16.6.3 indicated-hydrogen locant cannot be empty".into());
    }
    let mut segments = Vec::new();
    if let Some(locant) = locant {
        segments.push(StyledToken {
            text: locant.into(),
            style: TextStyle::Roman,
        });
    }
    segments.push(StyledToken {
        text: "H".into(),
        style: TextStyle::Italic,
    });
    Ok(StyledText { segments })
}

/// P-16.6.4 classifies the terms explicitly identified by the recommendations.
pub fn descriptor_style(term: &str) -> Result<TextStyle, String> {
    if matches!(
        term,
        "tert"
            | "E"
            | "Z"
            | "cis"
            | "trans"
            | "r"
            | "s"
            | "c"
            | "t"
            | "R"
            | "S"
            | "R*"
            | "S*"
            | "rel"
            | "meso"
            | "ambo"
            | "rac"
            | "M"
            | "P"
            | "Ra"
            | "Sa"
            | "Rp"
            | "Sp"
            | "TPY-3"
            | "TS-3"
            | "SS-4"
            | "TBPY"
            | "SPY"
            | "OC"
            | "retro"
    ) {
        Ok(TextStyle::Italic)
    } else if matches!(
        term,
        "iso" | "abeo" | "apo" | "cyclo" | "de" | "des" | "homo" | "nor" | "seco"
    ) {
        Ok(TextStyle::Roman)
    } else {
        Err("P-16.6.4 descriptor is not in the explicit italic/Roman classification".into())
    }
}

fn begins_with_vowel(value: &str) -> bool {
    value.chars().next().is_some_and(|character| {
        matches!(
            character.to_ascii_lowercase(),
            'a' | 'e' | 'i' | 'o' | 'u' | 'y'
        )
    })
}

/// P-16.7 renders all six systematic elisions and all seven protected no-elision contexts.
pub fn join_vowel_junction(
    left: &str,
    right: &str,
    context: VowelJunction,
) -> Result<String, String> {
    if left.is_empty() || right.is_empty() {
        return Err("P-16.7 vowel junction requires two nonempty components".into());
    }
    let protected = matches!(
        context,
        VowelJunction::ConjunctiveName
            | VowelJunction::SkeletalReplacementPrefix
            | VowelJunction::HomogeneousAcyclicHeterohydride
            | VowelJunction::MultiplicativeParentCompound
            | VowelJunction::MultiplicativePrefixBeforeSubstituent
            | VowelJunction::CompoundOrComplexPrefix
            | VowelJunction::FusionAttachedComponent
    );
    if protected {
        return Ok(format!("{left}{right}"));
    }
    let permitted_initial = match context {
        VowelJunction::MultiplicativePrefixBeforeAOrO => {
            right.starts_with('a') || right.starts_with('o')
        }
        _ => begins_with_vowel(right),
    };
    if !permitted_initial {
        return Err("P-16.7 elision context requires the prescribed following vowel".into());
    }
    let expected_terminal = match context {
        VowelJunction::ParentHydrideOrUnsaturationEnding => 'e',
        VowelJunction::HantzschWidmanAPrefix
        | VowelJunction::MultiplicativePrefixBeforeAOrO
        | VowelJunction::ElementAPrefixInRepeatingUnit => 'a',
        VowelJunction::FunctionalReplacementInfix
        | VowelJunction::BenzoBeforeVowelInitialHeterocycle => 'o',
        _ => unreachable!(),
    };
    if !left.ends_with(expected_terminal) {
        return Err(format!(
            "P-16.7 expected terminal {expected_terminal} for elision"
        ));
    }
    let mut joined = left[..left.len() - expected_terminal.len_utf8()].to_owned();
    joined.push_str(right);
    Ok(joined)
}

/// P-16.8.1 inserts o between consonants in functional replacement nomenclature.
pub fn functional_replacement_junction(left: &str, right: &str) -> Result<String, String> {
    let final_character = left
        .chars()
        .last()
        .ok_or("P-16.8.1 left component is empty")?;
    let initial_character = right
        .chars()
        .next()
        .ok_or("P-16.8.1 right component is empty")?;
    let is_consonant = |character: char| {
        character.is_ascii_alphabetic()
            && !matches!(character.to_ascii_lowercase(), 'a' | 'e' | 'i' | 'o' | 'u')
    };
    if !is_consonant(final_character) || !is_consonant(initial_character) {
        return Err("P-16.8.1 euphonic o is inserted only between consonants".into());
    }
    Ok(format!("{left}o{right}"))
}

/// P-16.8.2 inserts a between a polyunsaturated parent root and the multiplied ene/yne ending.
pub fn polyunsaturated_junction(root: &str, ending: &str) -> Result<String, String> {
    let multiplied = (2..=9999).any(|number| {
        super::fundamentals::basic_numerical_term(number).is_ok_and(|prefix| {
            ending.contains(&format!("{prefix}en")) || ending.contains(&format!("{prefix}yn"))
        })
    });
    if root.is_empty() || !multiplied {
        return Err("P-16.8.2 requires a polyene, polyyne, or polyenyne ending".into());
    }
    Ok(format!("{root}a{ending}"))
}

/// P-16.9.6 groups four or more prime marks into groups of three.
pub fn render_primes(count: usize) -> Result<String, String> {
    if count == 0 {
        return Ok(String::new());
    }
    let mut groups = Vec::new();
    let mut remaining = count;
    while remaining > 0 {
        let size = remaining.min(3);
        groups.push("′".repeat(size));
        remaining -= size;
    }
    Ok(groups.join(" "))
}

pub fn parse_primes(value: &str) -> Result<usize, String> {
    if value.is_empty() {
        return Ok(0);
    }
    let groups: Vec<&str> = value.split(' ').collect();
    if groups
        .iter()
        .any(|group| group.is_empty() || group.chars().any(|character| character != '′'))
    {
        return Err("P-16.9 primes must use U+2032 and single spaces between groups".into());
    }
    if groups.len() > 1
        && (groups[..groups.len() - 1]
            .iter()
            .any(|group| group.chars().count() != 3)
            || groups.last().is_some_and(|group| group.chars().count() > 3))
    {
        return Err("P-16.9.6 multiple primes must be grouped in threes".into());
    }
    Ok(groups.iter().map(|group| group.chars().count()).sum())
}

fn superscript_number(number: usize) -> String {
    number
        .to_string()
        .chars()
        .map(|digit| match digit {
            '0' => '⁰',
            '1' => '¹',
            '2' => '²',
            '3' => '³',
            '4' => '⁴',
            '5' => '⁵',
            '6' => '⁶',
            '7' => '⁷',
            '8' => '⁸',
            '9' => '⁹',
            _ => unreachable!(),
        })
        .collect()
}

fn parse_superscript_number(value: &str) -> Result<Option<usize>, String> {
    if value.is_empty() {
        return Ok(None);
    }
    let digits: Result<String, String> = value
        .chars()
        .map(|character| match character {
            '⁰' => Ok('0'),
            '¹' => Ok('1'),
            '²' => Ok('2'),
            '³' => Ok('3'),
            '⁴' => Ok('4'),
            '⁵' => Ok('5'),
            '⁶' => Ok('6'),
            '⁷' => Ok('7'),
            '⁸' => Ok('8'),
            '⁹' => Ok('9'),
            _ => Err("P-16.9 parent positions must be superscript arabic numbers".into()),
        })
        .collect();
    Ok(Some(
        digits?
            .parse()
            .map_err(|_| "invalid superscript parent position")?,
    ))
}

impl NitrogenLocant {
    pub fn render(&self) -> Result<StyledText, String> {
        match self.class {
            NitrogenLocantClass::HydrazideImidamideOrHydrazonamide
                if self.parent_position.is_some() =>
            {
                return Err("P-16.9.1 uses primes without a parent-position superscript".into());
            }
            NitrogenLocantClass::SymmetricPolyfunctional
                if self.parent_position.is_none() || self.primes != 0 =>
            {
                return Err("P-16.9.2 uses a superscript parent locant without primes".into());
            }
            NitrogenLocantClass::OtherOrNonsymmetric if self.parent_position.is_none() => {
                return Err(
                    "P-16.9.3 requires a superscript parent locant with the prime series".into(),
                );
            }
            _ => {}
        }
        let mut segments = vec![StyledToken {
            text: "N".into(),
            style: TextStyle::Italic,
        }];
        if self.primes > 0 {
            segments.push(StyledToken {
                text: render_primes(self.primes)?,
                style: TextStyle::Roman,
            });
        }
        if let Some(position) = self.parent_position {
            segments.push(StyledToken {
                text: superscript_number(position),
                style: TextStyle::Roman,
            });
        }
        Ok(StyledText { segments })
    }

    pub fn parse(value: &str, class: NitrogenLocantClass) -> Result<Self, String> {
        let rest = value
            .strip_prefix('N')
            .ok_or("P-16.9 nitrogen locant must begin with italic N")?;
        let split = rest
            .find(|character: char| {
                matches!(
                    character,
                    '⁰' | '¹' | '²' | '³' | '⁴' | '⁵' | '⁶' | '⁷' | '⁸' | '⁹'
                )
            })
            .unwrap_or(rest.len());
        let primes = parse_primes(&rest[..split])?;
        let parent_position = parse_superscript_number(&rest[split..])?;
        let locant = Self {
            class,
            parent_position,
            primes,
        };
        locant.render()?;
        Ok(locant)
    }
}

impl ChalcogenLocant {
    pub fn render(&self) -> Result<StyledText, String> {
        if !matches!(self.symbol.as_str(), "O" | "S" | "Se" | "Te" | "Po")
            || self.parent_position == 0
        {
            return Err(
                "P-16.9.2 chalcogen locant requires O/S/Se/Te/Po and a positive parent position"
                    .into(),
            );
        }
        Ok(StyledText {
            segments: vec![
                StyledToken {
                    text: self.symbol.clone(),
                    style: TextStyle::Italic,
                },
                StyledToken {
                    text: superscript_number(self.parent_position),
                    style: TextStyle::Roman,
                },
            ],
        })
    }

    pub fn parse(value: &str) -> Result<Self, String> {
        let split = value
            .char_indices()
            .find(|(_, character)| {
                matches!(
                    character,
                    '⁰' | '¹' | '²' | '³' | '⁴' | '⁵' | '⁶' | '⁷' | '⁸' | '⁹'
                )
            })
            .map(|(index, _)| index)
            .ok_or("P-16.9.2 chalcogen locant requires a superscript parent position")?;
        let parent_position = parse_superscript_number(&value[split..])?
            .ok_or("P-16.9.2 missing superscript parent position")?;
        let locant = Self {
            symbol: value[..split].into(),
            parent_position,
        };
        locant.render()?;
        Ok(locant)
    }
}

/// P-16.9.4 puts primes after the number and before a fused-ring letter.
pub fn differentiated_locant(
    number: usize,
    primes: usize,
    fused_letter: Option<char>,
) -> Result<String, String> {
    if fused_letter.is_some_and(|letter| !letter.is_ascii_lowercase()) {
        return Err("P-16.9.4 fused-ring locant letter must be lower case".into());
    }
    Ok(format!(
        "{number}{}{}",
        render_primes(primes)?,
        fused_letter
            .map(|letter| letter.to_string())
            .unwrap_or_default()
    ))
}

/// P-16.9.5 records the three additional normative domains rather than accepting free-form primes.
pub const fn other_prime_context_is_normative(context: OtherPrimeContext) -> bool {
    matches!(
        context,
        OtherPrimeContext::Fusion
            | OtherPrimeContext::FullereneFusion
            | OtherPrimeContext::NaturalProductFusion
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn p16_0_and_p16_1_case_and_iupac_spelling() {
        validate_initial_case("ethane", false).unwrap();
        assert!(validate_initial_case("Ethane", false).is_err());
        for valid in ["sulfur", "aluminium", "caesium"] {
            normalize_element_spelling(valid).unwrap();
        }
        for invalid in ["sulphur", "aluminum", "cesium"] {
            assert!(normalize_element_spelling(invalid).is_err());
        }
    }

    #[test]
    fn p16_2_punctuation_rules_render_normative_shapes() {
        assert_eq!(comma_separated(&[1, 2]).unwrap(), "1,2");
        assert_eq!(full_stop_separated(&[3, 2, 1]).unwrap(), "3.2.1");
        assert_eq!(
            related_locant_sets(&[vec!["1".into(), "2".into()], vec!["3".into(), "4".into()]])
                .unwrap(),
            "1:2;3:4"
        );
        assert_eq!(locanted_fragment("2", "chloro").unwrap(), "2-chloro");
        assert_eq!(fusion_descriptor("1,2", "a").unwrap(), "1,2-a");
        assert_eq!(
            stereodescriptor("2E", "but-2-ene").unwrap(),
            "(2E)-but-2-ene"
        );
        assert_eq!(
            adduct_name(&["carbon monoxide", "methylborane"]).unwrap(),
            "carbon monoxide—methylborane"
        );
        assert_eq!(
            spaced_components(SpaceContext::AcidOrSalt, &["acetic", "acid"]).unwrap(),
            "acetic acid"
        );
        assert!(spaced_components(SpaceContext::SubstitutiveName, &["ethyl", "benzene"]).is_err());
    }

    #[test]
    fn p16_3_all_basic_and_complex_categories_are_exhaustive() {
        let basic = [
            MultipliedComponent::FunctionalOrCumulativeSuffix,
            MultipliedComponent::SimpleSubstituent { has_locants: false },
            MultipliedComponent::SkeletalReplacementPrefix,
            MultipliedComponent::RetainedOrSystematicComponent,
            MultipliedComponent::SimpleFunctionalModifier,
        ];
        for component in basic {
            assert_eq!(multiplicative_style(component), MultiplicativeStyle::Basic);
        }
        let complex = [
            MultipliedComponent::CompoundOrComplexPrefix,
            MultipliedComponent::ThioicOrDithioicSuffix,
            MultipliedComponent::MultipleCumulativeSuffix,
            MultipliedComponent::SubstitutedFunctionalModifier,
            MultipliedComponent::SubstitutedParentCompound,
            MultipliedComponent::AmbiguousMononuclearGroup,
            MultipliedComponent::RetainedDivalentGroup,
            MultipliedComponent::ReplacementNameComponent,
            MultipliedComponent::FusionNameComponent,
            MultipliedComponent::BeginsWithDi,
        ];
        for component in complex {
            assert_eq!(
                multiplicative_style(component),
                MultiplicativeStyle::Complex
            );
        }
        assert_eq!(
            multiply_component(2, "methyl", basic[1]).unwrap(),
            "dimethyl"
        );
        assert_eq!(
            multiply_component(
                2,
                "propan-2-yl",
                MultipliedComponent::SimpleSubstituent { has_locants: true }
            )
            .unwrap(),
            "di(propan-2-yl)"
        );
        assert_eq!(
            multiply_component(
                2,
                "2-chloropropan-2-yl",
                MultipliedComponent::CompoundOrComplexPrefix
            )
            .unwrap(),
            "bis(2-chloropropan-2-yl)"
        );
        assert_eq!(
            multiply_component(
                3,
                "sulfanyl",
                MultipliedComponent::AmbiguousMononuclearGroup
            )
            .unwrap(),
            "tris(sulfanyl)"
        );
        assert_eq!(
            multiply_component(2, "decyl", MultipliedComponent::SimpleBeginningWithDec).unwrap(),
            "di(decyl)"
        );
        assert_eq!(
            multiply_component(
                2,
                "benzene-1-sulfonic acid",
                MultipliedComponent::FunctionalizedParentWithLocants
            )
            .unwrap(),
            "di(benzene-1-sulfonic acid)"
        );
    }

    #[test]
    fn p16_4_other_numerical_terms_are_distinct() {
        assert_eq!(ring_assembly_prefix(2), Some("bi"));
        assert_eq!(ring_assembly_prefix(3), Some("ter"));
        assert_eq!(ring_assembly_prefix(4), Some("quater"));
        assert_eq!(mono_prefix(false), None);
        assert_eq!(mono_prefix(true), Some("mono"));
        assert!(validate_numerical_term("monokis", true).is_err());
        assert!(validate_numerical_term("sesqui", true).is_err());
        validate_numerical_term("sesqui", false).unwrap();
    }

    #[test]
    fn p16_5_contexts_and_nesting_cover_round_square_and_curly_rules() {
        assert_eq!(
            enclosure_for(EnclosureContext::CompoundOrComplexPrefix),
            Enclosure::Round
        );
        assert_eq!(
            enclosure_for(EnclosureContext::FusionBridgeSpiroOrRingAssembly),
            Enclosure::Square
        );
        assert_eq!(
            enclosure_for(EnclosureContext::PrefixContainingSquareAndRound),
            Enclosure::Curly
        );
        assert_eq!(nested_enclose("x", 6).unwrap(), "{[({[(x)]})]}");
        assert!(!counts_for_nesting(NestingMarkRole::AddedIndicatedHydrogen));
        assert!(!counts_for_nesting(
            NestingMarkRole::IntegralFusionSpiroAssemblyOrVonBaeyer
        ));
        assert!(counts_for_nesting(NestingMarkRole::Stereochemistry));
        validate_balanced_enclosures("3-({5-[(phenyl)oxy]pentyl}oxy)propane").unwrap();
        assert!(validate_balanced_enclosures("([)]").is_err());
    }

    #[test]
    fn p16_6_1_lowercase_italic_fusion_and_discouraged_benzene_letters() {
        assert_eq!(fusion_site_letter('b').unwrap().style, TextStyle::Italic);
        assert!(fusion_site_letter('B').is_err());
        assert!(benzene_relative_descriptor('o', true).is_err());
        assert_eq!(
            benzene_relative_descriptor('m', false).unwrap().style,
            TextStyle::Italic
        );
    }

    #[test]
    fn p16_6_2_through_6_4_preserve_italic_semantics() {
        assert_eq!(
            element_attachment_locant("N").unwrap().style,
            TextStyle::Italic
        );
        assert!(element_attachment_locant("Xx").is_err());
        let hydrogen = indicated_hydrogen(Some("1")).unwrap();
        assert_eq!(hydrogen.plain_text(), "1H");
        assert_eq!(hydrogen.segments[0].style, TextStyle::Roman);
        assert_eq!(hydrogen.segments[1].style, TextStyle::Italic);
        for italic in [
            "tert", "E", "cis", "R*", "rel", "meso", "Ra", "TPY-3", "retro",
        ] {
            assert_eq!(descriptor_style(italic).unwrap(), TextStyle::Italic);
        }
        for roman in [
            "iso", "abeo", "apo", "cyclo", "de", "des", "homo", "nor", "seco",
        ] {
            assert_eq!(descriptor_style(roman).unwrap(), TextStyle::Roman);
        }
    }

    #[test]
    fn p16_7_1_all_elision_families_render_normative_examples() {
        assert_eq!(
            join_vowel_junction(
                "pentane",
                "al",
                VowelJunction::ParentHydrideOrUnsaturationEnding
            )
            .unwrap(),
            "pentanal"
        );
        assert_eq!(
            join_vowel_junction("thia", "azole", VowelJunction::HantzschWidmanAPrefix).unwrap(),
            "thiazole"
        );
        assert_eq!(
            join_vowel_junction(
                "tetra",
                "amine",
                VowelJunction::MultiplicativePrefixBeforeAOrO
            )
            .unwrap(),
            "tetramine"
        );
        assert_eq!(
            join_vowel_junction(
                "disila",
                "oxane",
                VowelJunction::ElementAPrefixInRepeatingUnit
            )
            .unwrap(),
            "disiloxane"
        );
        assert_eq!(
            join_vowel_junction(
                "chlorido",
                "imidic",
                VowelJunction::FunctionalReplacementInfix
            )
            .unwrap(),
            "chloridimidic"
        );
        assert_eq!(
            join_vowel_junction(
                "benzo",
                "oxepine",
                VowelJunction::BenzoBeforeVowelInitialHeterocycle
            )
            .unwrap(),
            "benzoxepine"
        );
    }

    #[test]
    fn p16_7_2_all_protected_families_retain_terminal_vowels() {
        let examples = [
            (
                "benzene",
                "acetic",
                VowelJunction::ConjunctiveName,
                "benzeneacetic",
            ),
            (
                "tetrasila",
                "undecane",
                VowelJunction::SkeletalReplacementPrefix,
                "tetrasilaundecane",
            ),
            (
                "nona",
                "azane",
                VowelJunction::HomogeneousAcyclicHeterohydride,
                "nonaazane",
            ),
            (
                "tetra",
                "acetic",
                VowelJunction::MultiplicativeParentCompound,
                "tetraacetic",
            ),
            (
                "tetra",
                "iodo",
                VowelJunction::MultiplicativePrefixBeforeSubstituent,
                "tetraiodo",
            ),
            (
                "chloro",
                "amino",
                VowelJunction::CompoundOrComplexPrefix,
                "chloroamino",
            ),
            (
                "cyclopropa",
                "anthracene",
                VowelJunction::FusionAttachedComponent,
                "cyclopropaanthracene",
            ),
        ];
        for (left, right, context, expected) in examples {
            assert_eq!(join_vowel_junction(left, right, context).unwrap(), expected);
        }
    }

    #[test]
    fn p16_8_euphonic_vowels_are_semantic_operations() {
        assert_eq!(
            functional_replacement_junction("sulfon", "diimidic").unwrap(),
            "sulfonodiimidic"
        );
        assert_eq!(
            functional_replacement_junction("phosphon", "nitridic").unwrap(),
            "phosphononitridic"
        );
        assert!(functional_replacement_junction("sulfono", "imidic").is_err());
        assert_eq!(
            polyunsaturated_junction("but", "-1,3-diene").unwrap(),
            "buta-1,3-diene"
        );
        assert_eq!(
            polyunsaturated_junction("hex", "-1,3-dien-5-yne").unwrap(),
            "hexa-1,3-dien-5-yne"
        );
    }

    #[test]
    fn p16_9_1_through_9_3_nitrogen_locants_roundtrip_by_class() {
        let values = [
            NitrogenLocant {
                class: NitrogenLocantClass::HydrazideImidamideOrHydrazonamide,
                parent_position: None,
                primes: 1,
            },
            NitrogenLocant {
                class: NitrogenLocantClass::SymmetricPolyfunctional,
                parent_position: Some(4),
                primes: 0,
            },
            NitrogenLocant {
                class: NitrogenLocantClass::OtherOrNonsymmetric,
                parent_position: Some(3),
                primes: 1,
            },
        ];
        for locant in &values {
            let rendered = locant.render().unwrap().plain_text();
            assert_eq!(
                NitrogenLocant::parse(&rendered, locant.class).unwrap(),
                locant.clone()
            );
        }
        assert_eq!(values[0].render().unwrap().plain_text(), "N′");
        assert_eq!(values[1].render().unwrap().plain_text(), "N⁴");
        assert_eq!(values[2].render().unwrap().plain_text(), "N′³");
        let sulfur = ChalcogenLocant {
            symbol: "S".into(),
            parent_position: 3,
        };
        assert_eq!(sulfur.render().unwrap().plain_text(), "S³");
        assert_eq!(ChalcogenLocant::parse("S³").unwrap(), sulfur);
    }

    #[test]
    fn p16_9_4_and_9_5_prime_positions_and_domains_are_typed() {
        assert_eq!(differentiated_locant(1, 2, None).unwrap(), "1′′");
        assert_eq!(differentiated_locant(4, 1, Some('a')).unwrap(), "4′a");
        assert!(differentiated_locant(4, 1, Some('A')).is_err());
        for context in [
            OtherPrimeContext::Fusion,
            OtherPrimeContext::FullereneFusion,
            OtherPrimeContext::NaturalProductFusion,
        ] {
            assert!(other_prime_context_is_normative(context));
        }
    }

    #[test]
    fn p16_9_6_long_prime_strings_group_and_parse_in_threes() {
        assert_eq!(render_primes(3).unwrap(), "′′′");
        assert_eq!(render_primes(8).unwrap(), "′′′ ′′′ ′′");
        assert_eq!(parse_primes("′′′ ′′′ ′′").unwrap(), 8);
        assert!(parse_primes("′′′′ ′′′′").is_err());
    }
}
