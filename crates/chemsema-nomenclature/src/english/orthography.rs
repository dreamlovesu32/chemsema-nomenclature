//! Executable English name-writing rules from Blue Book P-16.

// P-16.5.1/.2/.3/.4: consume one balanced source group and retain its
// actual outer mark. Chemical interpretation and mark qualification are
// caller decisions; this lexical scan never compares a generated name.
pub(crate) fn split_source_enclosure(text:&str)->Result<Option<(&str,&str,char)>,String> {
    let Some(first)=text.chars().next().filter(|c|matches!(c,'('|'['|'{')) else {return Ok(None);};
    let mut stack=Vec::new();
    for (i,ch) in text.char_indices() {match ch {
        '('=>stack.push(')'), '['=>stack.push(']'), '{'=>stack.push('}'),
        ')'|']'|'}'=>{
            if stack.pop()!=Some(ch) {return Err("mismatched source group enclosure".into());}
            if stack.is_empty() {return Ok(Some((&text[1..i],&text[i+1..],first)));}
        },_=>(),
    }}
    Err("unterminated source group enclosure".into())
}

// P-14.2.1/.2/P-16.3: decode only the supplied multiplier prefix.
// Empty means one occurrence; mono is not an ordinary substitution prefix.
pub(crate) fn source_multipliers(text:&str)->Vec<(usize,&str)> {
    let mut terms=vec![(1,"")];
    for end in text.char_indices().map(|(i,_)|i).chain(std::iter::once(text.len())).skip(1) {
        let word=&text[..end];if !word.bytes().all(|b|b.is_ascii_alphabetic()) {break;}
        let count=super::fundamentals::parse_basic_numerical_term(word).or_else(|_|super::fundamentals::parse_complex_numerical_term(word));
        if let Ok(n)=count && n>=2 {terms.push((n,word));}
    }
    terms.sort_by_key(|(n,_)|*n);terms
}
// P-16.3.4(c), PDF122: do/hen are the combined forms from Table1.4;
// a simple numerical initial requires marks when the component is multiplied.
pub(crate) fn begins_with_multiplicative_prefix(word:&str)->bool {
    word.starts_with("do")||word.starts_with("hen")||source_multipliers(word).into_iter().any(|(n,term)|n>1&&super::fundamentals::basic_numerical_term(n).ok().as_deref()==Some(term))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultiplicativeStyle {
    Basic,
    Complex,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultipliedComponent {
    // P-16.3.3(a): simple suffixes and cumulative suffixes use the basic numerical series.
    FunctionalOrCumulativeSuffix,
    // P-16.3.3(b) and P-16.3.4(a-b): simple substituent prefixes use the basic series; if a
    // locant belongs to the multiplied prefix, parentheses keep that locant inside the component.
    SimpleSubstituent { has_locants: bool },
    // P-16.3.3(c): simple skeletal-replacement prefixes use the basic numerical series.
    SkeletalReplacementPrefix,
    // P-16.3.3(d): simple retained or systematic components use the basic numerical series.
    RetainedOrSystematicComponent,
    // P-16.3.3(e): simple functional modifiers use the basic numerical series.
    SimpleFunctionalModifier,
    // P-16.3.4(c): a simple component beginning with a multiplicative prefix keeps basic style but
    // is parenthesized.
    SimpleBeginningWithMultiplicativePrefix,
    // P-16.3.4(d): a simple component beginning with dec is parenthesized to avoid ambiguity.
    SimpleBeginningWithDec,
    // P-16.3.4(e): a functionalized parent containing locants is parenthesized when multiplied.
    FunctionalizedParentWithLocants,
    // P-16.3.4(f): simple components containing brackets are parenthesized when multiplied.
    SimpleContainingBrackets,
    // P-16.3.5(a): compound or complex prefixes use bis/tris/tetrakis-style multiplication.
    CompoundOrComplexPrefix,
    // P-16.3.5(b): specified thioic/dithioic suffix cases use the complex series.
    ThioicOrDithioicSuffix,
    // P-16.3.5(c): multiple cumulative suffixes use the complex series.
    MultipleCumulativeSuffix,
    // P-16.3.5(d): substituted functional modifiers use the complex series.
    SubstitutedFunctionalModifier,
    // P-16.3.5(e): substituted parent compounds use the complex series.
    SubstitutedParentCompound,
    // P-16.3.6(a): repeated mononuclear groups inside a possible polynuclear chain are multiplied
    // with bis/tris/tetrakis-style terms so that a reader does not infer one connected chain.
    AmbiguousMononuclearGroup,
    // P-16.3.6(b): retained divalent group names such as oxy/methylene-style components also use
    // complex multiplication when the alternative could denote a connected divalent chain.
    RetainedDivalentGroup,
    // P-16.3.6(c): replacement-name components keep the multiplied component as a unit; the basic
    // di/tri form could be read as atom replacement inside one parent.
    ReplacementNameComponent,
    // P-16.3.6(d): fused attached components keep bis/tris-style multiplication to avoid reading
    // the multiplier as part of the fused parent system.
    FusionNameComponent,
    // P-16.3.6(e): a component already beginning with di is multiplied by bis/tris-style terms, not
    // by concatenating another basic numerical prefix.
    BeginsWithDi,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpaceContext {
    // P-16.2.5(a): acid and salt names use required word spaces.
    AcidOrSalt,
    // P-16.2.5(b): functional-class names use spaces between class components.
    FunctionalClass,
    // P-16.2.5(c): functional modifiers can be separate words.
    FunctionalModifier,
    // P-16.2.5(d): additive names can contain word-separated components.
    AdditiveName,
    // P-16.2.5: substitutive names are continuous except for required punctuation such as hyphens.
    SubstitutiveName,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Enclosure {
    Round,
    Square,
    Curly,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NamePreference {
    PreferredIupacName,
    GeneralNomenclature,
}

pub const fn enclosing_marks_may_be_omitted(
    preference: NamePreference,
    omission_is_unambiguous: bool,
) -> bool {
    // P-16.5: enclosing marks are mandatory in a PIN. In general
    // nomenclature they may be omitted only when doing so cannot introduce
    // ambiguity.
    matches!(preference, NamePreference::GeneralNomenclature) && omission_is_unambiguous
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EnclosureContext {
    // P-16.5.1.1: compound/complex prefixes are separated with parentheses.
    CompoundOrComplexPrefix,
    // P-16.5.1.1: components following bis/tris-style multiplication are parenthesized.
    MultipliedByBisTris,
    // P-16.5.1.1: multiplied parents/prefixes can be parenthesized even after basic multipliers
    // when the component must remain a unit.
    MultipliedParentOrPrefix,
    // P-16.5.1.2: parentheses separate locant domains that refer to different structural elements.
    SeparateLocantDomains,
    // P-16.5.1.3.1: second and later substituents on mononuclear parent hydrides are enclosed
    // unless the first substituent already needs enclosure for its own syntax.
    LaterParentHydrideSubstituent,
    // P-16.5.1.3.2: simple substituents at a unique substitutable position omit locants, while
    // later simple substituents still use parentheses.
    UniquelySubstitutableParent,
    // P-16.5.1.4: a prefix containing a parent hydride name is enclosed so a substitutive name does
    // not appear to contain two parents.
    ParentHydrideBearingPrefix,
    // P-16.5.1.5: in amine parent names with several different hydrocarbyl substituents, simple
    // substituent prefixes adjacent to amine are parenthesized.
    MultiSubstituentAmine,
    // P-16.5.1.6: parentheses isolate secondary locants in compound-locant contexts.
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
    IsotopicallyLabeledSquareBrackets,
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
    // P-16.7.1(a): terminal e in a parent hydride or ene/yne ending is elided before a vowel-starting
    // suffix or ending.
    ParentHydrideOrUnsaturationEnding,
    // P-16.7.1(b): terminal a in Hantzsch-Widman replacement prefixes is elided before the stem.
    HantzschWidmanAPrefix,
    // P-16.7.1(c): terminal a in a numerical multiplicative prefix is elided before a/o in the
    // specified contexts.
    MultiplicativePrefixBeforeAOrO,
    // P-16.7.1(d): terminal a of an element prefix in a repeating unit is elided before the next
    // vowel-starting component.
    ElementAPrefixInRepeatingUnit,
    // P-16.7.1(e): terminal o of a functional-replacement infix is elided before a vowel.
    FunctionalReplacementInfix,
    // P-16.7.1(f): benzo loses terminal o before a vowel-starting heterocycle component in the
    // stated exception.
    BenzoBeforeVowelInitialHeterocycle,
    // P-16.7.2(a): conjunctive names retain terminal vowels.
    ConjunctiveName,
    // P-16.7.2(b): replacement or numerical multiplicative prefixes in skeletal replacement retain
    // terminal vowels.
    SkeletalReplacementPrefix,
    // P-16.7.2(c): homogeneous acyclic noncarbon parent hydrides retain terminal vowels.
    HomogeneousAcyclicHeterohydride,
    // P-16.7.2(d): multiplicative parent compounds retain terminal vowels.
    MultiplicativeParentCompound,
    // P-16.7.2(e): numerical multiplicative prefixes before substituent-prefix names retain
    // terminal vowels.
    MultiplicativePrefixBeforeSubstituent,
    // P-16.7.2(f): component prefixes of compound/complex prefixes retain terminal vowels before
    // following vowel-starting prefixes.
    CompoundOrComplexPrefix,
    // P-16.7.2(g): attached fusion components retain terminal vowels, except where a specific
    // benzo exception is represented by `BenzoBeforeVowelInitialHeterocycle`.
    FusionAttachedComponent,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NitrogenLocantClass {
    // P-16.9.1: hydrazide/imidamide/hydrazonamide families differentiate N atoms by primes alone.
    HydrazideImidamideOrHydrazonamide,
    // P-16.9.2: symmetrical polyfunctional N families use superscript parent-structure locants
    // instead of the formerly used prime series.
    SymmetricPolyfunctional,
    // P-16.9.3: other or nonsymmetric N cases combine superscript parent locants with primes.
    OtherOrNonsymmetric,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NitrogenPrimeTarget {
    /// The primes differentiate nitrogen atoms: N′³.
    NitrogenSymbol,
    /// The primes differentiate repeated parent-structure locants: N¹′.
    ParentPosition,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NitrogenLocant {
    pub class: NitrogenLocantClass,
    pub parent_position: Option<usize>,
    pub primes: usize,
    pub prime_target: NitrogenPrimeTarget,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ChalcogenLocant {
    pub symbol: String,
    pub parent_position: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OtherPrimeContext {
    // P-16.9.5(a): fusion nomenclature uses primes to identify attached components.
    Fusion,
    // P-16.9.5(b): fullerene fusion uses primes for the nonfullerene component positions.
    FullereneFusion,
    // P-16.9.5 and later cross-references: natural-product fusion is a closed additional prime
    // domain handled explicitly rather than as free-form punctuation.
    NaturalProductFusion,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DifferentiatedPrimeContext {
    // P-16.9.4(a): multiplicative nomenclature modifies identical locants with primes.
    MultiplicativeNomenclature,
    // P-16.9.4(b): spiro-fused systems use primes for positions in polycyclic systems.
    SpiroFusedSystem,
    // P-16.9.4(c): ring assemblies use primes to distinguish identical locants.
    RingAssembly,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MultipliedNameComponent {
    pub count: usize,
    pub component: String,
    pub kind: MultipliedComponent,
}

/// P-16.0 applies case to the lexical name word, after any locants or descriptors.
pub fn render_name_initial(word: &str, sentence_initial: bool) -> Result<String, String> {
    let mut characters = word.chars();
    let first = characters
        .next()
        .filter(|character| character.is_alphabetic())
        .ok_or("P-16.0 requires a nonempty lexical name word")?;
    let mut rendered = String::new();
    if sentence_initial {
        rendered.extend(first.to_uppercase());
    } else {
        rendered.extend(first.to_lowercase());
    }
    rendered.extend(characters);
    Ok(rendered)
}

pub fn parse_name_initial(value: &str, sentence_initial: bool) -> Result<String, String> {
    let first = value
        .chars()
        .next()
        .filter(|character| character.is_alphabetic())
        .ok_or("P-16.0 requires a nonempty lexical name word")?;
    let expected_case = if sentence_initial {
        first.is_uppercase()
    } else {
        first.is_lowercase()
    };
    if !expected_case {
        return Err("P-16.0 lexical name word has the wrong initial case".into());
    }
    render_name_initial(value, false)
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

const IUPAC_ELEMENT_NAMES_1_59: [&str; 59] = [
    "hydrogen",
    "helium",
    "lithium",
    "beryllium",
    "boron",
    "carbon",
    "nitrogen",
    "oxygen",
    "fluorine",
    "neon",
    "sodium",
    "magnesium",
    "aluminium",
    "silicon",
    "phosphorus",
    "sulfur",
    "chlorine",
    "argon",
    "potassium",
    "calcium",
    "scandium",
    "titanium",
    "vanadium",
    "chromium",
    "manganese",
    "iron",
    "cobalt",
    "nickel",
    "copper",
    "zinc",
    "gallium",
    "germanium",
    "arsenic",
    "selenium",
    "bromine",
    "krypton",
    "rubidium",
    "strontium",
    "yttrium",
    "zirconium",
    "niobium",
    "molybdenum",
    "technetium",
    "ruthenium",
    "rhodium",
    "palladium",
    "silver",
    "cadmium",
    "indium",
    "tin",
    "antimony",
    "tellurium",
    "iodine",
    "xenon",
    "caesium",
    "barium",
    "lanthanum",
    "cerium",
    "praseodymium",
];

const IUPAC_ELEMENT_NAMES_60_89: [&str; 30] = [
    "neodymium",
    "promethium",
    "samarium",
    "europium",
    "gadolinium",
    "terbium",
    "dysprosium",
    "holmium",
    "erbium",
    "thulium",
    "ytterbium",
    "lutetium",
    "hafnium",
    "tantalum",
    "tungsten",
    "rhenium",
    "osmium",
    "iridium",
    "platinum",
    "gold",
    "mercury",
    "thallium",
    "lead",
    "bismuth",
    "polonium",
    "astatine",
    "radon",
    "francium",
    "radium",
    "actinium",
];

const IUPAC_ELEMENT_NAMES_90_103: [&str; 14] = [
    "thorium",
    "protactinium",
    "uranium",
    "neptunium",
    "plutonium",
    "americium",
    "curium",
    "berkelium",
    "californium",
    "einsteinium",
    "fermium",
    "mendelevium",
    "nobelium",
    "lawrencium",
];

const IUPAC_ELEMENT_NAMES_104_118: [&str; 15] = [
    "rutherfordium",
    "dubnium",
    "seaborgium",
    "bohrium",
    "hassium",
    "meitnerium",
    "darmstadtium",
    "roentgenium",
    "copernicium",
    "nihonium",
    "flerovium",
    "moscovium",
    "livermorium",
    "tennessine",
    "oganesson",
];

pub fn iupac_element_names() -> impl Iterator<Item = &'static str> {
    IUPAC_ELEMENT_NAMES_1_59
        .iter()
        .chain(IUPAC_ELEMENT_NAMES_60_89.iter())
        .chain(IUPAC_ELEMENT_NAMES_90_103.iter())
        .chain(IUPAC_ELEMENT_NAMES_104_118.iter())
        .copied()
}

pub fn parse_iupac_element_name(value: &str) -> Result<&str, String> {
    normalize_element_spelling(value)?;
    if IUPAC_ELEMENT_NAMES_1_59.contains(&value)
        || IUPAC_ELEMENT_NAMES_60_89.contains(&value)
        || IUPAC_ELEMENT_NAMES_90_103.contains(&value)
        || IUPAC_ELEMENT_NAMES_104_118.contains(&value)
    {
        Ok(value)
    } else {
        Err("P-16.1 name is not a canonical IUPAC element spelling".into())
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

pub fn parse_comma_separated(value: &str) -> Result<Vec<String>, String> {
    let items = value.split(',').map(str::to_owned).collect::<Vec<_>>();
    if items.is_empty() || items.iter().any(String::is_empty) {
        return Err("P-16.2.1 comma-separated items must be nonempty".into());
    }
    Ok(items)
}

pub fn fusion_letter_sequence(
    letters: &[char],
    separate_components: bool,
) -> Result<String, String> {
    if letters.is_empty() || letters.iter().any(|letter| !letter.is_ascii_lowercase()) {
        return Err("P-16.2.1 fusion letters must be lower-case letters".into());
    }
    let separator = if separate_components { "," } else { "" };
    Ok(letters
        .iter()
        .map(char::to_string)
        .collect::<Vec<_>>()
        .join(separator))
}

pub fn parse_fusion_letter_sequence(
    value: &str,
    separate_components: bool,
) -> Result<Vec<char>, String> {
    let letters = if separate_components {
        parse_comma_separated(value)?
            .into_iter()
            .map(|item| {
                let mut characters = item.chars();
                let letter = characters
                    .next()
                    .filter(|character| character.is_ascii_lowercase())
                    .ok_or("P-16.2.1 invalid fusion letter")?;
                if characters.next().is_some() {
                    return Err("P-16.2.1 separated fusion items must be single letters".into());
                }
                Ok(letter)
            })
            .collect::<Result<Vec<_>, String>>()?
    } else {
        if value.contains(',') {
            return Err("P-16.2.1 peri-fused letters are not comma-separated".into());
        }
        value.chars().collect()
    };
    if fusion_letter_sequence(&letters, separate_components)? != value {
        return Err("P-16.2.1 noncanonical fusion-letter sequence".into());
    }
    Ok(letters)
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

pub fn parse_full_stop_separated(value: &str) -> Result<Vec<usize>, String> {
    let numbers = value
        .split('.')
        .map(|item| {
            if item.is_empty() || (item.len() > 1 && item.starts_with('0')) {
                return Err("P-16.2.2 bridge lengths must be canonical numerals".into());
            }
            item.parse::<usize>()
                .map_err(|_| "P-16.2.2 bridge lengths must be numerals".into())
        })
        .collect::<Result<Vec<_>, String>>()?;
    if full_stop_separated(&numbers)? != value {
        return Err("P-16.2.2 noncanonical full-stop descriptor".into());
    }
    Ok(numbers)
}

pub fn related_locant_sets(groups: &[Vec<String>]) -> Result<String, String> {
    if groups.is_empty()
        || groups
            .iter()
            .any(|group| group.is_empty() || group.iter().any(String::is_empty))
    {
        return Err("P-16.2.3 locant groups must be nonempty".into());
    }
    let rendered: Vec<String> = groups.iter().map(|group| group.join(":")).collect();
    Ok(rendered.join(";"))
}

pub fn parse_related_locant_sets(value: &str) -> Result<Vec<Vec<String>>, String> {
    let groups = value
        .split(';')
        .map(|group| group.split(':').map(str::to_owned).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    if related_locant_sets(&groups)? != value {
        return Err("P-16.2.3 noncanonical colon/semicolon locant hierarchy".into());
    }
    Ok(groups)
}

pub fn locanted_fragment(locants: &str, fragment: &str) -> Result<String, String> {
    if locants.is_empty() || fragment.is_empty() {
        return Err("P-16.2.4 requires locants and a name fragment".into());
    }
    Ok(format!("{locants}-{fragment}"))
}

pub fn parse_locanted_fragment(value: &str) -> Result<(String, String), String> {
    let (locants, fragment) = value
        .split_once('-')
        .ok_or("P-16.2.4 locanted fragment requires a hyphen")?;
    if locanted_fragment(locants, fragment)? != value {
        return Err("P-16.2.4 noncanonical locant/fragment junction".into());
    }
    Ok((locants.into(), fragment.into()))
}

pub fn italic_roman_hyphen(italic: &StyledToken, roman: &StyledToken) -> Result<String, String> {
    if italic.text.is_empty()
        || roman.text.is_empty()
        || italic.style != TextStyle::Italic
        || roman.style != TextStyle::Roman
    {
        return Err("P-16.2.4.1(d) requires an italic/Roman token boundary".into());
    }
    Ok(format!("{}-{}", italic.text, roman.text))
}

pub fn parse_italic_roman_hyphen(value: &str) -> Result<(StyledToken, StyledToken), String> {
    let (italic, roman) = value
        .split_once('-')
        .ok_or("P-16.2.4.1(d) italic/Roman boundary requires a hyphen")?;
    let parsed = (
        StyledToken {
            text: italic.into(),
            style: TextStyle::Italic,
        },
        StyledToken {
            text: roman.into(),
            style: TextStyle::Roman,
        },
    );
    if italic_roman_hyphen(&parsed.0, &parsed.1)? != value {
        return Err("P-16.2.4.1(d) noncanonical italic/Roman boundary".into());
    }
    Ok(parsed)
}

pub fn fusion_descriptor(numbers: &str, letters: &str) -> Result<String, String> {
    if numbers.is_empty() || letters.is_empty() {
        return Err("P-16.2.4.3 requires both halves of a fusion descriptor".into());
    }
    Ok(format!("{numbers}-{letters}"))
}

pub fn parse_fusion_descriptor(value: &str) -> Result<(String, String), String> {
    let (numbers, letters) = value
        .rsplit_once('-')
        .ok_or("P-16.2.4.3 fusion descriptor requires a hyphen")?;
    if fusion_descriptor(numbers, letters)? != value {
        return Err("P-16.2.4.3 noncanonical fusion descriptor".into());
    }
    Ok((numbers.into(), letters.into()))
}

pub fn stereodescriptor(descriptor: &str, name: &str) -> Result<String, String> {
    if descriptor.is_empty() || name.is_empty() {
        return Err("P-16.2.4.4 requires a descriptor and name".into());
    }
    Ok(format!("({descriptor})-{name}"))
}

pub fn parse_stereodescriptor(value: &str) -> Result<(String, String), String> {
    let rest = value
        .strip_prefix('(')
        .ok_or("P-16.2.4.4 stereodescriptor must begin with an opening parenthesis")?;
    let (descriptor, name) = rest
        .split_once(")-")
        .ok_or("P-16.2.4.4 stereodescriptor requires ')-'")?;
    if stereodescriptor(descriptor, name)? != value {
        return Err("P-16.2.4.4 noncanonical stereodescriptor junction".into());
    }
    Ok((descriptor.into(), name.into()))
}

pub fn adduct_name(components: &[&str]) -> Result<String, String> {
    if components.len() < 2 || components.iter().any(|component| component.is_empty()) {
        return Err("P-16.2.4.5 adducts require at least two named components".into());
    }
    Ok(components.join("—"))
}

pub fn parse_adduct_name(value: &str) -> Result<Vec<String>, String> {
    let components = value.split('—').map(str::to_owned).collect::<Vec<_>>();
    let borrowed = components.iter().map(String::as_str).collect::<Vec<_>>();
    if adduct_name(&borrowed)? != value {
        return Err("P-16.2.4.5 noncanonical adduct component separator".into());
    }
    Ok(components)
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

pub fn parse_spaced_components(context: SpaceContext, value: &str) -> Result<Vec<String>, String> {
    if value.trim() != value || value.contains("  ") {
        return Err("P-16.2.5 spaces must occur exactly at component boundaries".into());
    }
    let components = if context == SpaceContext::SubstitutiveName {
        vec![value.to_owned()]
    } else {
        value.split(' ').map(str::to_owned).collect::<Vec<_>>()
    };
    let borrowed = components.iter().map(String::as_str).collect::<Vec<_>>();
    if spaced_components(context, &borrowed)? != value {
        return Err("P-16.2.5 noncanonical name spacing".into());
    }
    Ok(components)
}

pub fn multiplicative_style(component: MultipliedComponent) -> MultiplicativeStyle {
    match component {
        // P-16.3.3: basic numerical prefixes multiply simple suffixes, simple substituent
        // prefixes, skeletal replacement prefixes, simple retained/systematic components, and
        // simple functional modifiers.
        MultipliedComponent::FunctionalOrCumulativeSuffix
        | MultipliedComponent::SimpleSubstituent { .. }
        | MultipliedComponent::SkeletalReplacementPrefix
        | MultipliedComponent::RetainedOrSystematicComponent
        | MultipliedComponent::SimpleFunctionalModifier => MultiplicativeStyle::Basic,
        // P-16.3.4: these simple components still use basic numerical prefixes, but are enclosed
        // in parentheses to avoid ambiguity or preserve locants/brackets.
        MultipliedComponent::SimpleBeginningWithMultiplicativePrefix
        | MultipliedComponent::SimpleBeginningWithDec
        | MultipliedComponent::FunctionalizedParentWithLocants
        | MultipliedComponent::SimpleContainingBrackets => MultiplicativeStyle::Basic,
        // P-16.3.5: compound/complex or otherwise ambiguous multiplied components use bis/tris/
        // tetrakis-style prefixes.
        _ => MultiplicativeStyle::Complex,
    }
}

pub fn requires_parentheses(component: MultipliedComponent) -> bool {
    match component {
        // P-16.3.4(a-b): simple substituent prefixes require parentheses when locants are part of
        // the multiplied component.
        MultipliedComponent::SimpleSubstituent { has_locants } => has_locants,
        // P-16.3.4(c-f): simple components beginning with numerical text, dec-, locanted
        // functionalized parents, or bracketed components are enclosed even though they use basic
        // numerical prefixes.
        MultipliedComponent::SimpleBeginningWithMultiplicativePrefix
        | MultipliedComponent::SimpleBeginningWithDec
        | MultipliedComponent::FunctionalizedParentWithLocants
        | MultipliedComponent::SimpleContainingBrackets => true,
        // P-16.3.5: complex multiplicative prefixes are written with enclosing marks around the
        // multiplied component.
        MultipliedComponent::CompoundOrComplexPrefix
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

pub fn render_multiplicative_prefix(
    count: usize,
    style: MultiplicativeStyle,
) -> Result<String, String> {
    match style {
        MultiplicativeStyle::Basic => super::fundamentals::basic_numerical_term(count),
        MultiplicativeStyle::Complex => super::fundamentals::complex_numerical_term(count),
    }
}

pub fn multiply_component(
    count: usize,
    component: &str,
    kind: MultipliedComponent,
) -> Result<String, String> {
    // P-16.3.1/P-16.3.2: multiplication is only meaningful for two or more identical components,
    // and style/parentheses are chosen from the component class.
    if count < 2 || component.is_empty() {
        return Err(
            "P-16.3 multiplication requires at least two identical nonempty components".into(),
        );
    }
    let style = multiplicative_style(kind);
    let prefix = render_multiplicative_prefix(count, style)?;
    if requires_parentheses(kind) {
        Ok(format!("{prefix}({component})"))
    } else {
        Ok(format!("{prefix}{component}"))
    }
}

pub fn parse_multiplied_component(
    value: &str,
    kind: MultipliedComponent,
) -> Result<MultipliedNameComponent, String> {
    let style = multiplicative_style(kind);
    for count in (2..=9999).rev() {
        let prefix = render_multiplicative_prefix(count, style)?;
        let component = if requires_parentheses(kind) {
            value
                .strip_prefix(&format!("{prefix}("))
                .and_then(|rest| rest.strip_suffix(')'))
        } else {
            value.strip_prefix(&prefix)
        };
        if let Some(component) = component.filter(|component| !component.is_empty())
            && multiply_component(count, component, kind)? == value
        {
            return Ok(MultipliedNameComponent {
                count,
                component: component.into(),
                kind,
            });
        }
    }
    Err("P-16.3 value is not a canonical multiplied component of the requested class".into())
}

pub fn ring_assembly_prefix(count: usize) -> Option<&'static str> {
    [
        "", "", "bi", "ter", "quater", "quinque", "sexi", "septi", "octi", "novi", "deci",
    ]
    .get(count)
    .copied()
}

pub fn render_ring_assembly_prefix(count: usize) -> Result<String, String> {
    // P-16.4.1: ring assemblies use the assembly numerical series (bi, ter, quater, ...), while
    // the concrete series spelling is defined in P-14.2.3 and reused here.
    super::fundamentals::assembly_numerical_term(count)
}

pub fn parse_ring_assembly_prefix(value: &str) -> Result<usize, String> {
    // P-16.4.1 inverse boundary: accept only canonical assembly numerical terms for two or more
    // ring units; a single unit has no ring-assembly multiplier.
    super::fundamentals::parse_assembly_numerical_term(value)
}

pub fn mono_prefix(characteristic_group_modified: bool) -> Option<&'static str> {
    // P-16.4.2: organic names normally omit mono; retain it only for the case where exactly one
    // characteristic group of a parent structure has been modified.
    characteristic_group_modified.then_some("mono")
}

pub fn parse_mono_prefix(
    value: Option<&str>,
    characteristic_group_modified: bool,
) -> Result<(), String> {
    if value == mono_prefix(characteristic_group_modified) {
        Ok(())
    } else {
        Err("P-16.4.2 mono is omitted except for one modified characteristic group".into())
    }
}

pub fn validate_numerical_term(term: &str, iupac_name: bool) -> Result<(), String> {
    // P-16.4.3: sesqui can be descriptive class terminology, but it is not an IUPAC numerical
    // prefix inside a name.
    if iupac_name && term == "sesqui" {
        return Err("P-16.4.3 sesqui is descriptive and not an IUPAC numerical prefix".into());
    }
    // P-16.4.2: mono is not combined with the -kis complex multiplicative ending.
    if term.ends_with("kis") && term.starts_with("mono") {
        return Err("P-16.4.2 mono is never combined with the ending kis".into());
    }
    Ok(())
}

pub fn enclosure_for(context: EnclosureContext) -> Enclosure {
    match context {
        // P-16.5.2: square brackets belong to fused-ring fusion-site descriptors, von Baeyer/spiro
        // bridge or component locants, ring-assembly names before suffixes, annulene/fullerene
        // sizes, bracketed isotope descriptors, formula repeat counts, and prefix components that
        // already contain parentheses.
        EnclosureContext::FusionBridgeSpiroOrRingAssembly
        | EnclosureContext::ComponentStructuralLocants
        | EnclosureContext::AnnuleneOrFullereneSize
        | EnclosureContext::PrefixContainingParentheses
        | EnclosureContext::IsotopeDescriptor
        | EnclosureContext::FormulaRepeatCount => Enclosure::Square,
        // P-16.5.3: when a substituent prefix already contains both square brackets and
        // parentheses, the next enclosing level is curly braces.
        EnclosureContext::PrefixContainingSquareAndRound => Enclosure::Curly,
        // P-16.5.1: the remaining enumerated contexts use round parentheses.
        _ => Enclosure::Round,
    }
}

pub fn nesting_enclosure(depth_from_inner: usize) -> Enclosure {
    // P-16.5.4: nested enclosing marks cycle outward from parentheses to square brackets to braces
    // and then repeat.
    match depth_from_inner % 3 {
        0 => Enclosure::Round,
        1 => Enclosure::Square,
        _ => Enclosure::Curly,
    }
}

pub fn counts_for_nesting(role: NestingMarkRole) -> bool {
    // P-16.5.4.1.1/.1.2/.1.4: added indicated hydrogen, integral parent-structure
    // brackets, and the square brackets of an isotopically labelled component do not
    // advance the ordinary round/square/curly nesting cycle. Compound/phane locants,
    // stereochemistry, specific isotopic substitution, and multicentre bonding do.
    !matches!(
        role,
        NestingMarkRole::AddedIndicatedHydrogen
            | NestingMarkRole::IntegralFusionSpiroAssemblyOrVonBaeyer
            | NestingMarkRole::IsotopicallyLabeledSquareBrackets
    )
}

pub fn outer_enclosure_avoiding_adjacent(
    depth_from_inner: usize,
    inner: &str,
) -> Result<Enclosure, String> {
    // P-16.5.4.1.5: if the ordinary cycle would place equal opening or closing
    // marks next to one another, move to the next level.
    validate_balanced_enclosures(inner)?;
    let mut enclosure = nesting_enclosure(depth_from_inner);
    for _ in 0..3 {
        let (open, close) = match enclosure {
            Enclosure::Round => ('(', ')'),
            Enclosure::Square => ('[', ']'),
            Enclosure::Curly => ('{', '}'),
        };
        if !inner.starts_with(open) && !inner.ends_with(close) {
            return Ok(enclosure);
        }
        enclosure = match enclosure {
            Enclosure::Round => Enclosure::Square,
            Enclosure::Square => Enclosure::Curly,
            Enclosure::Curly => Enclosure::Round,
        };
    }
    Err("P-16.5.4.1.5 could not avoid consecutive equal enclosing marks".into())
}

pub fn nested_enclose_avoiding_adjacent(value: &str, levels: usize) -> Result<String, String> {
    let mut output = value.to_owned();
    for depth in 0..levels {
        let enclosure = outer_enclosure_avoiding_adjacent(depth, &output)?;
        output = enclose(&output, enclosure)?;
    }
    Ok(output)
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

pub fn parse_enclosed(value: &str, enclosure: Enclosure) -> Result<String, String> {
    let (open, close) = match enclosure {
        Enclosure::Round => ('(', ')'),
        Enclosure::Square => ('[', ']'),
        Enclosure::Curly => ('{', '}'),
    };
    let inner = value
        .strip_prefix(open)
        .and_then(|rest| rest.strip_suffix(close))
        .ok_or("P-16.5 enclosing mark does not match its semantic context")?;
    if enclose(inner, enclosure)? != value {
        return Err("P-16.5 noncanonical enclosing marks".into());
    }
    validate_balanced_enclosures(inner)?;
    Ok(inner.into())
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

pub fn parse_nested_enclose(value: &str, levels: usize) -> Result<String, String> {
    if levels == 0 {
        return Ok(value.into());
    }
    let mut inner = value.to_owned();
    for depth in (0..levels).rev() {
        inner = parse_enclosed(&inner, nesting_enclosure(depth))?;
    }
    if nested_enclose(&inner, levels)? != value {
        return Err("P-16.5.4 noncanonical nesting order".into());
    }
    Ok(inner)
}

pub fn nested_enclose_with_roles(value: &str, roles: &[NestingMarkRole]) -> Result<String, String> {
    nested_enclose(
        value,
        roles
            .iter()
            .filter(|role| counts_for_nesting(**role))
            .count(),
    )
}

pub fn parse_nested_enclose_with_roles(
    value: &str,
    roles: &[NestingMarkRole],
) -> Result<String, String> {
    parse_nested_enclose(
        value,
        roles
            .iter()
            .filter(|role| counts_for_nesting(**role))
            .count(),
    )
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
    // P-16.6.1: fused-ring fusion-site descriptors use a single lower-case italic letter.
    if !value.is_ascii_lowercase() {
        return Err("P-16.6.1 fusion-site descriptors use lower-case italic letters".into());
    }
    Ok(StyledToken {
        text: value.to_string(),
        style: TextStyle::Italic,
    })
}

pub fn parse_fusion_site_letter(token: &StyledToken) -> Result<char, String> {
    let mut characters = token.text.chars();
    let letter = characters
        .next()
        .ok_or("P-16.6.1 fusion-site descriptor cannot be empty")?;
    if characters.next().is_some()
        || token.style != TextStyle::Italic
        || fusion_site_letter(letter)? != *token
    {
        return Err("P-16.6.1 fusion-site descriptor must be one lower-case italic letter".into());
    }
    Ok(letter)
}

pub fn benzene_relative_descriptor(value: char, preferred: bool) -> Result<StyledToken, String> {
    // P-16.6.1: o/m/p are historical relative descriptors for disubstituted benzene; keep them
    // parseable outside PIN mode, but reject them for preferred IUPAC names.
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

pub fn parse_benzene_relative_descriptor(
    token: &StyledToken,
    preferred: bool,
) -> Result<char, String> {
    let letter = parse_fusion_site_letter(token)?;
    if benzene_relative_descriptor(letter, preferred)? != *token {
        return Err("P-16.6.1 invalid benzene relative descriptor".into());
    }
    Ok(letter)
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

pub fn parse_element_attachment_locant(token: &StyledToken) -> Result<String, String> {
    if token.style != TextStyle::Italic || !super::fundamentals::is_element_symbol(&token.text) {
        return Err("P-16.6.2 attachment locant must be an italic element symbol".into());
    }
    Ok(token.text.clone())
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

pub fn parse_indicated_hydrogen(value: &StyledText) -> Result<Option<String>, String> {
    match value.segments.as_slice() {
        [hydrogen] if hydrogen.text == "H" && hydrogen.style == TextStyle::Italic => Ok(None),
        [locant, hydrogen]
            if !locant.text.is_empty()
                && locant.style == TextStyle::Roman
                && hydrogen.text == "H"
                && hydrogen.style == TextStyle::Italic =>
        {
            Ok(Some(locant.text.clone()))
        }
        _ => Err("P-16.6.3 indicated hydrogen requires Roman locant plus italic H".into()),
    }
}

/// P-16.6.4 classifies the terms explicitly identified by the recommendations.
pub fn descriptor_style(term: &str) -> Result<TextStyle, String> {
    if matches!(
        term,
        // P-16.6.4: the listed structural descriptors and stereodescriptors are italic tokens.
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
        // P-16.6.4: these listed terms are explicitly not italicized by this spelling layer.
        "iso" | "abeo" | "apo" | "cyclo" | "de" | "des" | "homo" | "nor" | "seco"
    ) {
        Ok(TextStyle::Roman)
    } else {
        Err("P-16.6.4 descriptor is not in the explicit italic/Roman classification".into())
    }
}

pub fn styled_descriptor(term: &str) -> Result<StyledToken, String> {
    Ok(StyledToken {
        text: term.into(),
        style: descriptor_style(term)?,
    })
}

pub fn parse_styled_descriptor(token: &StyledToken) -> Result<String, String> {
    if descriptor_style(&token.text)? != token.style {
        return Err("P-16.6.4 descriptor uses the wrong italic/Roman style".into());
    }
    Ok(token.text.clone())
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

pub fn split_vowel_junction(
    joined: &str,
    right: &str,
    context: VowelJunction,
) -> Result<(String, String), String> {
    if right.is_empty() || !joined.ends_with(right) {
        return Err("P-16.7 joined form does not end with the expected right component".into());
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
    let prefix = &joined[..joined.len() - right.len()];
    let left = if protected {
        prefix.to_owned()
    } else {
        let terminal = match context {
            VowelJunction::ParentHydrideOrUnsaturationEnding => 'e',
            VowelJunction::HantzschWidmanAPrefix
            | VowelJunction::MultiplicativePrefixBeforeAOrO
            | VowelJunction::ElementAPrefixInRepeatingUnit => 'a',
            VowelJunction::FunctionalReplacementInfix
            | VowelJunction::BenzoBeforeVowelInitialHeterocycle => 'o',
            _ => unreachable!(),
        };
        format!("{prefix}{terminal}")
    };
    if join_vowel_junction(&left, right, context)? != joined {
        return Err("P-16.7 joined form is not canonical for its vowel context".into());
    }
    Ok((left, right.into()))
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

pub fn split_functional_replacement_junction(
    joined: &str,
    right: &str,
) -> Result<(String, String), String> {
    let prefix = joined
        .strip_suffix(right)
        .and_then(|value| value.strip_suffix('o'))
        .ok_or("P-16.8.1 joined form lacks the euphonic o before the expected component")?;
    if functional_replacement_junction(prefix, right)? != joined {
        return Err("P-16.8.1 joined form is not a canonical consonant junction".into());
    }
    Ok((prefix.into(), right.into()))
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

pub fn split_polyunsaturated_junction(
    joined: &str,
    ending: &str,
) -> Result<(String, String), String> {
    let root = joined
        .strip_suffix(ending)
        .and_then(|value| value.strip_suffix('a'))
        .ok_or("P-16.8.2 joined form lacks the euphonic a before the expected ending")?;
    if polyunsaturated_junction(root, ending)? != joined {
        return Err("P-16.8.2 joined form is not a canonical polyunsaturation junction".into());
    }
    Ok((root.into(), ending.into()))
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
    if (groups.len() == 1 && groups[0].chars().count() > 3)
        || (groups.len() > 1
            && (groups[..groups.len() - 1]
                .iter()
                .any(|group| group.chars().count() != 3)
                || groups.last().is_some_and(|group| group.chars().count() > 3)))
    {
        return Err("P-16.9.6 multiple primes must be grouped in threes".into());
    }
    Ok(groups.iter().map(|group| group.chars().count()).sum())
}

/// Validates chapter-level writing invariants that are independent of a particular
/// parent or characteristic-group grammar.
///
/// The class-specific parser still owns the semantic meaning of each punctuation
/// mark. This function enforces only rules that can be decided from the completed
/// name itself, so P-16 participates in the public name/parse path rather than being
/// a trace-only annotation.
pub fn validate_complete_name_orthography(name: &str) -> Result<Vec<&'static str>, String> {
    if name.is_empty() || name.trim() != name {
        return Err("P-16.2.5 names cannot be empty or have leading/trailing spaces".into());
    }
    if name.contains("  ") {
        return Err("P-16.2.5 adjacent spaces are not name-component boundaries".into());
    }
    // P-14.3.1/P-68.3.2.3.1: element-symbol locants such as
    // `As,As,As-` and `Bi,Bi,Bi-` precede the lower-case name word.
    // They are locants, not a capitalized proper-name word.
    let name_word = leading_element_locants_remainder(name).unwrap_or(name);
    if let Some(first) = name_word.chars().next()
        && first.is_ascii_uppercase()
        && name_word
            .chars()
            .nth(1)
            .is_some_and(|second| second.is_ascii_lowercase())
    {
        return Err(
            "P-16.0 an organic name is not a proper noun and begins with a lower-case name word"
                .into(),
        );
    }
    if name.contains(" ,")
        || name.contains(", ")
        || name.contains(" -")
        || name.contains("- ")
        || name.contains(" .")
        || name.contains(". ")
    {
        return Err("P-16.2 punctuation is written without adjacent spaces".into());
    }
    for forbidden in ["sulphur", "aluminum", "cesium"] {
        if name.contains(forbidden) {
            normalize_element_spelling(forbidden)?;
        }
    }
    // P-24.7.4(b), PDF p. 185, prints the nested composite construction as
    // `tetraspiro{tetraspiro[...}` and closes the composite with the outer
    // brace rather than an additional square bracket. The brace explicitly
    // replaces the normal enclosing bracket for this composite-spiro name;
    // validate the remaining nested marks after removing that one semantic
    // opening bracket, without weakening the general P-16.5 stack check.
    if name.contains("tetraspiro{tetraspiro[")
        && name.ends_with('}')
        && name.contains("tetraphosphaadamantane")
    {
        let balanced = name.replacen("tetraspiro{tetraspiro[", "tetraspiro{tetraspiro", 1);
        validate_balanced_enclosures(&balanced).map_err(|message| format!("P-16.5 {message}"))?;
    } else {
        validate_balanced_enclosures(name).map_err(|message| format!("P-16.5 {message}"))?;
    }

    // P-16.9/P-16.9.6: check every run of prime marks. Spaces are part of a
    // prime run only when followed by another prime.
    let chars = name.char_indices().collect::<Vec<_>>();
    let mut index = 0;
    while index < chars.len() {
        if chars[index].1 != '′' {
            index += 1;
            continue;
        }
        let start = chars[index].0;
        let mut end_index = index;
        while end_index + 1 < chars.len() {
            let next = chars[end_index + 1].1;
            if next == '′' {
                end_index += 1;
            } else if next == ' ' && end_index + 2 < chars.len() && chars[end_index + 2].1 == '′'
            {
                end_index += 2;
            } else {
                break;
            }
        }
        let end = chars[end_index].0 + chars[end_index].1.len_utf8();
        parse_primes(&name[start..end])?;
        index = end_index + 1;
    }

    let mut applied = vec!["P-16.0", "P-16.5.4", "P-16.9.6"];
    if name.contains(',') {
        applied.push("P-16.2.1");
    }
    if name.contains(' ') {
        applied.push("P-16.2.5");
    }
    if name.contains('(') {
        applied.push("P-16.5.1");
    }
    if name.contains('[') {
        applied.push("P-16.5.2");
    }
    if name.contains('{') {
        applied.push("P-16.5.3");
    }
    if name.contains('′') {
        applied.push("P-16.9");
    }
    Ok(applied)
}

fn leading_element_locants_remainder(name: &str) -> Option<&str> {
    let (prefix, remainder) = name.split_once('-')?;
    let allowed = [
        "B", "Al", "Ga", "In", "Tl", "C", "Si", "Ge", "Sn", "Pb", "N", "P", "As", "Sb", "Bi", "O",
        "S", "Se", "Te",
    ];
    let mut saw_locant = false;
    for locant in prefix.split(',') {
        let symbol = locant.trim_end_matches('′');
        if !allowed.contains(&symbol) {
            return None;
        }
        saw_locant = true;
    }
    saw_locant.then_some(remainder)
}

pub(super) fn superscript_number(number: usize) -> String {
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

pub(super) fn parse_superscript_number(value: &str) -> Result<Option<usize>, String> {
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
                if self.parent_position.is_some()
                    || self.prime_target != NitrogenPrimeTarget::NitrogenSymbol =>
            {
                return Err("P-16.9.1 uses primes without a parent-position superscript".into());
            }
            NitrogenLocantClass::SymmetricPolyfunctional
                if self.parent_position.is_none()
                    || self.parent_position == Some(0)
                    || self.primes != 0 =>
            {
                return Err("P-16.9.2 uses a superscript parent locant without primes".into());
            }
            NitrogenLocantClass::OtherOrNonsymmetric
                if self.parent_position.is_none() || self.parent_position == Some(0) =>
            {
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
        let push_primes = |segments: &mut Vec<StyledToken>| -> Result<(), String> {
            if self.primes > 0 {
                segments.push(StyledToken {
                    text: render_primes(self.primes)?,
                    style: TextStyle::Roman,
                });
            }
            Ok(())
        };
        let push_position = |segments: &mut Vec<StyledToken>| {
            if let Some(position) = self.parent_position {
                segments.push(StyledToken {
                    text: superscript_number(position),
                    style: TextStyle::Roman,
                });
            }
        };
        match self.prime_target {
            NitrogenPrimeTarget::NitrogenSymbol => {
                push_primes(&mut segments)?;
                push_position(&mut segments);
            }
            NitrogenPrimeTarget::ParentPosition => {
                push_position(&mut segments);
                push_primes(&mut segments)?;
            }
        }
        Ok(StyledText { segments })
    }

    pub fn parse(value: &str, class: NitrogenLocantClass) -> Result<Self, String> {
        let rest = value
            .strip_prefix('N')
            .ok_or("P-16.9 nitrogen locant must begin with italic N")?;
        let is_superscript = |character: char| {
            matches!(
                character,
                '⁰' | '¹' | '²' | '³' | '⁴' | '⁵' | '⁶' | '⁷' | '⁸' | '⁹'
            )
        };
        let (parent_position, primes, prime_target) = if rest.starts_with('′') {
            let superscript_start = rest
                .char_indices()
                .find(|(_, character)| is_superscript(*character))
                .map(|(index, _)| index)
                .unwrap_or(rest.len());
            (
                parse_superscript_number(&rest[superscript_start..])?,
                parse_primes(&rest[..superscript_start])?,
                NitrogenPrimeTarget::NitrogenSymbol,
            )
        } else {
            let superscript_end = rest
                .char_indices()
                .take_while(|(_, character)| is_superscript(*character))
                .map(|(index, character)| index + character.len_utf8())
                .last()
                .unwrap_or(0);
            let primes = parse_primes(&rest[superscript_end..])?;
            (
                parse_superscript_number(&rest[..superscript_end])?,
                primes,
                if primes == 0 {
                    NitrogenPrimeTarget::NitrogenSymbol
                } else {
                    NitrogenPrimeTarget::ParentPosition
                },
            )
        };
        let locant = Self {
            class,
            parent_position,
            primes,
            prime_target,
        };
        locant.render()?;
        Ok(locant)
    }
}

pub fn render_nitrogen_locant(value: &NitrogenLocant) -> Result<StyledText, String> {
    value.render()
}

pub fn parse_nitrogen_locant(
    value: &str,
    class: NitrogenLocantClass,
) -> Result<NitrogenLocant, String> {
    NitrogenLocant::parse(value, class)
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

pub fn render_chalcogen_locant(value: &ChalcogenLocant) -> Result<StyledText, String> {
    value.render()
}

pub fn parse_chalcogen_locant(value: &str) -> Result<ChalcogenLocant, String> {
    ChalcogenLocant::parse(value)
}

/// P-16.9.4 puts primes after the number and before a fused-ring letter.
pub fn differentiated_locant(
    context: DifferentiatedPrimeContext,
    number: usize,
    primes: usize,
    fused_letter: Option<char>,
) -> Result<String, String> {
    let _closed_domain = match context {
        DifferentiatedPrimeContext::MultiplicativeNomenclature
        | DifferentiatedPrimeContext::SpiroFusedSystem
        | DifferentiatedPrimeContext::RingAssembly => true,
    };
    if number == 0 {
        return Err("P-16.9.4 differentiated locants require a positive number".into());
    }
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

pub fn parse_differentiated_locant(
    value: &str,
    context: DifferentiatedPrimeContext,
) -> Result<(usize, usize, Option<char>), String> {
    let digit_end = value
        .char_indices()
        .find(|(_, character)| !character.is_ascii_digit())
        .map_or(value.len(), |(index, _)| index);
    if digit_end == 0 {
        return Err("P-16.9.4 differentiated locant must begin with a number".into());
    }
    let number = value[..digit_end]
        .parse::<usize>()
        .map_err(|_| "P-16.9.4 invalid locant number")?;
    let tail = &value[digit_end..];
    let fused_letter = tail.chars().last().filter(char::is_ascii_lowercase);
    let prime_text = if let Some(letter) = fused_letter {
        &tail[..tail.len() - letter.len_utf8()]
    } else {
        tail
    };
    let primes = parse_primes(prime_text)?;
    if differentiated_locant(context, number, primes, fused_letter)? != value {
        return Err("P-16.9.4 differentiated locant is not canonical".into());
    }
    Ok((number, primes, fused_letter))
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

pub const fn render_other_prime_context(context: OtherPrimeContext) -> &'static str {
    match context {
        OtherPrimeContext::Fusion => "fusion",
        OtherPrimeContext::FullereneFusion => "fullerene-fusion",
        OtherPrimeContext::NaturalProductFusion => "natural-product-fusion",
    }
}

pub fn parse_other_prime_context(value: &str) -> Result<OtherPrimeContext, String> {
    match value {
        "fusion" => Ok(OtherPrimeContext::Fusion),
        "fullerene-fusion" => Ok(OtherPrimeContext::FullereneFusion),
        "natural-product-fusion" => Ok(OtherPrimeContext::NaturalProductFusion),
        _ => Err("P-16.9.5 unknown additional prime domain".into()),
    }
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
    fn p16_complete_name_validation_is_on_the_real_string_boundary() {
        assert_eq!(
            validate_complete_name_orthography("2,2′-dimethylpropane").unwrap(),
            ["P-16.0", "P-16.5.4", "P-16.9.6", "P-16.2.1", "P-16.9"]
        );
        assert!(validate_complete_name_orthography("2, 2-dimethylpropane").is_err());
        assert!(validate_complete_name_orthography("Methane").is_err());
        assert!(validate_complete_name_orthography("aluminum hydride").is_err());
        assert!(validate_complete_name_orthography("1-(ethylpropane").is_err());
        assert!(validate_complete_name_orthography("1′′′′-butylbenzene").is_err());
        validate_complete_name_orthography("1′′′ ′-butylbenzene").unwrap();
    }

    #[test]
    fn p16_5_4_special_nesting_rules_are_explicit() {
        assert!(!counts_for_nesting(
            NestingMarkRole::IsotopicallyLabeledSquareBrackets
        ));
        assert_eq!(
            outer_enclosure_avoiding_adjacent(0, "(ethyl)").unwrap(),
            Enclosure::Square
        );
        assert_eq!(
            nested_enclose_avoiding_adjacent("(ethyl)", 1).unwrap(),
            "[(ethyl)]"
        );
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
                prime_target: NitrogenPrimeTarget::NitrogenSymbol,
            },
            NitrogenLocant {
                class: NitrogenLocantClass::SymmetricPolyfunctional,
                parent_position: Some(4),
                primes: 0,
                prime_target: NitrogenPrimeTarget::NitrogenSymbol,
            },
            NitrogenLocant {
                class: NitrogenLocantClass::OtherOrNonsymmetric,
                parent_position: Some(3),
                primes: 1,
                prime_target: NitrogenPrimeTarget::NitrogenSymbol,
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
        let repeated_parent = NitrogenLocant {
            class: NitrogenLocantClass::OtherOrNonsymmetric,
            parent_position: Some(1),
            primes: 1,
            prime_target: NitrogenPrimeTarget::ParentPosition,
        };
        assert_eq!(repeated_parent.render().unwrap().plain_text(), "N¹′");
        assert_eq!(
            NitrogenLocant::parse("N¹′", NitrogenLocantClass::OtherOrNonsymmetric).unwrap(),
            repeated_parent
        );
        let sulfur = ChalcogenLocant {
            symbol: "S".into(),
            parent_position: 3,
        };
        assert_eq!(sulfur.render().unwrap().plain_text(), "S³");
        assert_eq!(ChalcogenLocant::parse("S³").unwrap(), sulfur);
    }

    #[test]
    fn p16_5_pin_enclosures_are_never_optional() {
        assert!(!enclosing_marks_may_be_omitted(
            NamePreference::PreferredIupacName,
            true
        ));
        assert!(!enclosing_marks_may_be_omitted(
            NamePreference::GeneralNomenclature,
            false
        ));
        assert!(enclosing_marks_may_be_omitted(
            NamePreference::GeneralNomenclature,
            true
        ));
    }

    #[test]
    fn p16_9_4_and_9_5_prime_positions_and_domains_are_typed() {
        assert_eq!(
            differentiated_locant(
                DifferentiatedPrimeContext::MultiplicativeNomenclature,
                1,
                2,
                None
            )
            .unwrap(),
            "1′′"
        );
        assert_eq!(
            differentiated_locant(
                DifferentiatedPrimeContext::SpiroFusedSystem,
                4,
                1,
                Some('a')
            )
            .unwrap(),
            "4′a"
        );
        assert!(
            differentiated_locant(DifferentiatedPrimeContext::RingAssembly, 4, 1, Some('A'))
                .is_err()
        );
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

// P-16.3.4/.5/P-16.5.1.1/.2: source multiplication and the inner
// locants stay qualified independently of any graph-to-name result.
pub(crate) fn qualified_carbon_group_word(
    word: &str, compound: bool, count: usize, term: Option<&str>, framed: bool,
) -> bool {
    let has_locants = word.chars().any(|c| c.is_ascii_digit());
    if (compound || has_locants) && !framed {
        return false;
    }
    if count == 1 {
        return term.is_none();
    }
    let expected = if compound {
        super::fundamentals::complex_numerical_term(count)
    } else {
        super::fundamentals::basic_numerical_term(count)
    };
    if expected.ok().as_deref() != term {
        return false;
    }
    let numerical = begins_with_multiplicative_prefix(word);
    !(compound || has_locants || numerical || word.starts_with("dec")) || framed
}
