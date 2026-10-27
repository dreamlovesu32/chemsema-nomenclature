//! P-66.1.1.4.3-.5 amido, azanediyl/imino, and oxamide-derived prefixes.

use super::alkane::ALKANE_ROOTS;
use crate::graph::{
    ChemicalGraphV1, FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P6611435ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    AmidoPreferred,
    AcylaminoGeneral,
    AzanediylOrImino,
    OxamoylImino,
    OxamideMultiplicative,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-66.1.1.4.3: change amide -> amido (and carboxamide ->
    // carboxamido); acylamino is a general alternative.
    // Closed C/O/N amido compositions are owned by the shared mapped plan.
    pin(
        "(4-acetamido-3-methylphenyl)arsonic acid",
        "CC(=O)NC1=C(C)C=C([As](=O)(O)O)C=C1",
        Method::AmidoPreferred,
    ),
    general(
        "[4-(acetylamino)-3-methylphenyl]arsonic acid",
        "CC(=O)NC1=C(C)C=C([As](=O)(O)O)C=C1",
        Method::AcylaminoGeneral,
    ),
    pin(
        "4-benzamidobenzene-1-sulfonic acid",
        "O=C(C1=CC=CC=C1)NC1=CC=C(S(=O)(=O)O)C=C1",
        Method::AmidoPreferred,
    ),
    general(
        "4-(benzoylamino)benzene-1-sulfonic acid",
        "O=C(C1=CC=CC=C1)NC1=CC=C(S(=O)(=O)O)C=C1",
        Method::AcylaminoGeneral,
    ),
    pin(
        "3-(methanesulfonamido)propanoic acid",
        "CS(=O)(=O)NCCC(=O)O",
        Method::AmidoPreferred,
    ),
    general(
        "3-[(methanesulfonyl)amino]propanoic acid",
        "CS(=O)(=O)NCCC(=O)O",
        Method::AcylaminoGeneral,
    ),
    pin(
        "(1-cyclohexylmethanesulfonamido)acetic acid",
        "C1CCCCC1CS(=O)(=O)NCC(=O)O",
        Method::AmidoPreferred,
    ),
    general(
        "[(cyclohexylmethyl)sulfonyl]aminoacetic acid",
        "C1CCCCC1CS(=O)(=O)NCC(=O)O",
        Method::AcylaminoGeneral,
    ),
    pin(
        "(N-cyclopropylmethanesulfonamido)acetic acid",
        "C1CC1N(S(=O)(=O)C)CC(=O)O",
        Method::AmidoPreferred,
    ),
    general(
        "[cyclopropyl(methanesulfonyl)amino]acetic acid",
        "C1CC1N(S(=O)(=O)C)CC(=O)O",
        Method::AcylaminoGeneral,
    ),
    pin(
        "2-(4-aminobenzene-1-sulfonamido)-1,3-thiazole-5-carboxylic acid",
        "NC1=CC=C(S(=O)(=O)NC2=NC=C(C(=O)O)S2)C=C1",
        Method::AmidoPreferred,
    ),
    general(
        "2-{[(4-aminophenyl)sulfonyl]amino}-1,3-thiazole-5-carboxylic acid",
        "NC1=CC=C(S(=O)(=O)NC2=NC=C(C(=O)O)S2)C=C1",
        Method::AcylaminoGeneral,
    ),
    pin(
        "2-(N-methylpropanamido)benzene-1-sulfonic acid",
        "CCC(=O)N(C)C1=C(S(=O)(=O)O)C=CC=C1",
        Method::AmidoPreferred,
    ),
    general(
        "2-[methyl(propanoyl)amino]benzene-1-sulfonic acid",
        "CCC(=O)N(C)C1=C(S(=O)(=O)O)C=CC=C1",
        Method::AcylaminoGeneral,
    ),
    pin(
        "4,4′-butanediamidodibenzoic acid",
        "O=C(O)C1=CC=C(NC(=O)CCC(=O)NC2=CC=C(C(=O)O)C=C2)C=C1",
        Method::AmidoPreferred,
    ),
    general(
        "4,4′-[butanedioylbis(azanediyl)]dibenzoic acid",
        "O=C(O)C1=CC=C(NC(=O)CCC(=O)NC2=CC=C(C(=O)O)C=C2)C=C1",
        Method::AcylaminoGeneral,
    ),
    pin(
        "N-methyl-N-(quinolin-4-yl)acetamide",
        "CC(=O)N(C)C1=CC=NC2=CC=CC=C12",
        Method::AmidoPreferred,
    ),
    pin(
        "N-(dibenzo[b,d]furan-1-yl)acetamide",
        "C1(=CC=CC=2OC3=C(C21)C=CC=C3)NC(C)=O",
        Method::AmidoPreferred,
    ),
    // P-66.1.1.4.4: divalent/trivalent N groups use acyl +
    // azanediyl/imino rather than amido.
    pin(
        "methyl 4-[(methanesulfonyl)imino]cyclohexane-1-carboxylate",
        "CS(=O)(=O)N=C1CCC(CC1)C(=O)OC",
        Method::AzanediylOrImino,
    ),
    // P-66.1.1.4.5: oxamide-derived monovalent and multiplicative prefixes.
    pin(
        "3-(oxamoylimino)propanoic acid",
        "NC(=O)C(=O)N=CCC(=O)O",
        Method::OxamoylImino,
    ),
    general(
        "3-{[amino(oxo)acetyl]imino}propanoic acid",
        "NC(=O)C(=O)N=CCC(=O)O",
        Method::OxamoylImino,
    ),
    pin(
        "N¹,N²-bis(cyanomethyl)oxamide",
        "N#CCNC(=O)C(=O)NCC#N",
        Method::OxamideMultiplicative,
    ),
];

const REJECTED: &[&str] = &[
    "2-sulfanilamido-1,3-thiazole-5-carboxylic acid",
    "4-(N-methylacetamido)quinoline",
    "4-[acetyl(methyl)amino]quinoline",
    "1-acetamidodibenzofuran",
    "1-(acetylamino)dibenzofuran",
    "2,2′-[oxalylbis(azanediyl)]diacetonitrile",
    "2,2′-[ethanedioylbis(azanediyl)]diacetonitrile",
];

const fn pin(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Preferred,
        smiles,
        method,
    }
}

const fn general(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Systematic,
        smiles,
        method,
    }
}

pub(crate) fn p66_1_1_4_3_5_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub(crate) fn name_p66_1_1_4_3_5_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p66_1_1_4_3_5_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    // P-66.1.1.4.4/P-45.1: covered acid-parent multiplication now
    // delegates to actual mapped N/acyl ports rather than a source answer row.
    if let Some(plan)=super::n_parent_link::plan_n_acyl_parent_links(graph)? {return plan.render(kind);}
    // P-66.1.1.4.5.1-.2 gives connectivity-specific oxamide fragments,
    // including distinctions that cannot be recovered from a plain radical
    // count. Resolve their typed free-valence topology before the simpler
    // amido family.
    if kind == NameKind::Preferred
        && !graph
            .free_valence_topology()
            .map_err(invalid)?
            .sites
            .is_empty()
        && let Some(fragment) = generated_oxamide_fragment(graph)?
    {
        return Ok(generated_oxamide_fragment_result(fragment));
    }
    // P-66.1.1.4.3 generated fragments always carry an explicit open
    // valence. Route them before comparing against complete source molecules;
    // this also prevents unrelated large examples from entering expensive
    // isomorphism searches for a small fragment.
    if !graph
        .free_valence_topology()
        .map_err(invalid)?
        .sites
        .is_empty()
        && let Some((preferred, general)) = generated_amido_prefix_names(graph)?
    {
        let name = match kind {
            NameKind::Preferred => preferred,
            NameKind::Systematic => general,
            _ => return Err(unsupported("unsupported P-66.1.1.4.3 name category")),
        };
        return Ok(generated_amido_result(&name, kind));
    }
    // P-66.1.1.4.3: migrated closed N-acyl chemistry uses the same
    // structural owner as the public engine, without an example match.
    if let Some(named)=mapped_amido_result(graph)? {
        if kind==NameKind::Preferred&&named.kind!=NameKind::Preferred {return Err(unsupported("P-100 defers PIN choice for this retained biological parent"));}
        return Ok(named);
    }
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is not a reviewed P-66.1.1.4.3-.5 example",
    ))
}

pub(crate) fn parse_p66_1_1_4_3_5(
    name: &str,
    kind: NameKind,
) -> Result<P6611435ParseResult, NamingFailure> {
    // P-12.4/P-15.3/P-66.1.1.4.4: retain direct source construction
    // and its qualification even for internal compatibility consumers.
    if let Some(p)=super::n_parent_link::parse_public(&crate::NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(kind)},&mut None)? {
        return Ok(P6611435ParseResult {graph:p.graph,canonical_name:p.canonical_name,decisions:p.decisions,kind:p.kind});
    }
    if p66_1_1_4_3_5_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is explicitly rejected by P-66.1.1.4.3-.5"),
        });
    }
    if kind == NameKind::Preferred
        && let Some(fragment) = generated_oxamide_fragment_from_name(name)
    {
        let graph = generated_oxamide_fragment_graph(fragment)?;
        let named = name_with_kind(&graph, kind)?;
        return Ok(P6611435ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if let Some(graph) = parse_generated_amido_prefix_name(name, kind)? {
        let named = name_with_kind(&graph, kind)?;
        if named.name != name {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "P-66.1.1.4.3 prefix is not canonical; graph selects `{}`",
                    named.name
                ),
            });
        }
        return Ok(P6611435ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    // P-12/P-66.1.1.4.3: source qualification precedes optional
    // realization; no regenerated string admits the interpreted graph.
    if let Some(designation)=super::organic_parser::carbamoyl_name_designation(name) {
        if let Some(parsed)=super::organic_parser::parse_organic_name(name)? {
            if let Some(named)=mapped_amido_result(&parsed.graph)? {
                if !designation.is_some_and(|d|d.satisfies(kind)){return Err(unsupported("amido source lacks its requested designation"));}
                return Ok(P6611435ParseResult {graph:parsed.graph,canonical_name:name.into(),decisions:named.decisions,kind});
            }
        }
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not a reviewed P-66.1.1.4.3-.5 example"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P6611435ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

// P-66.1.1.4.3: delegate only actual mapped N-acyl prefixes.
fn mapped_amido_result(g:&ChemicalGraphV1)->Result<Option<NamingResult>,NamingFailure> {
    let Some(p)=super::plan::plan_organic_graph(g)?.and_then(|p|p.structure)else{return Ok(None);};
    if !p.substituents().iter().any(|s|matches!(&s.structure,super::plan::SubstituentStructure::SubstitutedAmino {children,..} if children.iter().any(|c|matches!(c.structure,super::plan::SubstituentStructure::Acyl {..})))){return Ok(None);}
    p.render().map(Some)
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum OxamideFragment {
    Oxamoylamino,
    Oxamoylimino,
    Oxamoylazanediyl,
    OxalylBisAzanediyl,
    Oxalyldinitrilo,
    OxalylBisAzanylylidene,
}

const OXAMIDE_FRAGMENTS: &[OxamideFragment] = &[
    OxamideFragment::Oxamoylamino,
    OxamideFragment::Oxamoylimino,
    OxamideFragment::Oxamoylazanediyl,
    OxamideFragment::OxalylBisAzanediyl,
    OxamideFragment::Oxalyldinitrilo,
    OxamideFragment::OxalylBisAzanylylidene,
];

fn generated_oxamide_fragment_name(fragment: OxamideFragment) -> &'static str {
    match fragment {
        OxamideFragment::Oxamoylamino => "oxamoylamino",
        OxamideFragment::Oxamoylimino => "oxamoylimino",
        OxamideFragment::Oxamoylazanediyl => "oxamoylazanediyl",
        OxamideFragment::OxalylBisAzanediyl => "oxalylbis(azanediyl)",
        OxamideFragment::Oxalyldinitrilo => "oxalyldinitrilo",
        OxamideFragment::OxalylBisAzanylylidene => "oxalylbis(azanylylidene)",
    }
}

fn set_nitrogen_free_valences(
    graph: &mut ChemicalGraphV1,
    nitrogen_index: usize,
    orders: &[FreeValenceOrderV1],
    sites: &mut Vec<FreeValenceSiteV1>,
) -> Result<(), NamingFailure> {
    let valence = orders.iter().map(|order| order.bond_order()).sum::<u8>();
    let nitrogen = graph
        .atoms
        .get_mut(nitrogen_index)
        .ok_or_else(|| invalid("P-66.1.1.4.5 oxamide nitrogen is missing"))?;
    nitrogen.implicit_hydrogens = nitrogen
        .implicit_hydrogens
        .checked_sub(valence)
        .ok_or_else(|| invalid("P-66.1.1.4.5 free valence exceeds oxamide N-H valence"))?;
    nitrogen.radical = match valence {
        1 => RadicalState::Doublet,
        2 => RadicalState::Triplet,
        _ => {
            return Err(invalid(
                "P-66.1.1.4.5 supports mono- or divalent nitrogen fragments",
            ));
        }
    };
    sites.extend(orders.iter().cloned().map(|order| FreeValenceSiteV1 {
        atom: nitrogen.id.clone(),
        order,
    }));
    Ok(())
}

fn generated_oxamide_fragment_graph(
    fragment: OxamideFragment,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = crate::smiles::parse_smiles("NC(=O)C(=O)N").map_err(invalid)?;
    let nitrogens = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 7).then_some(index))
        .collect::<Vec<_>>();
    if nitrogens.len() != 2 {
        return Err(invalid(
            "P-66.1.1.4.5 oxamide graph must contain two nitrogens",
        ));
    }
    let mut sites = Vec::new();
    match fragment {
        // P-66.1.1.4.5.1: H2N-CO-CO-NH- and H2N-CO-CO-N=.
        OxamideFragment::Oxamoylamino => set_nitrogen_free_valences(
            &mut graph,
            nitrogens[1],
            &[FreeValenceOrderV1::Single],
            &mut sites,
        )?,
        OxamideFragment::Oxamoylimino => set_nitrogen_free_valences(
            &mut graph,
            nitrogens[1],
            &[FreeValenceOrderV1::Double],
            &mut sites,
        )?,
        // P-66.1.1.4.5.2: H2N-CO-CO-N< plus the three symmetric
        // multiplicative connectivities printed immediately below it.
        OxamideFragment::Oxamoylazanediyl => set_nitrogen_free_valences(
            &mut graph,
            nitrogens[1],
            &[FreeValenceOrderV1::Single, FreeValenceOrderV1::Single],
            &mut sites,
        )?,
        OxamideFragment::OxalylBisAzanediyl => {
            for nitrogen in &nitrogens {
                set_nitrogen_free_valences(
                    &mut graph,
                    *nitrogen,
                    &[FreeValenceOrderV1::Single],
                    &mut sites,
                )?;
            }
        }
        OxamideFragment::Oxalyldinitrilo => {
            for nitrogen in &nitrogens {
                set_nitrogen_free_valences(
                    &mut graph,
                    *nitrogen,
                    &[FreeValenceOrderV1::Single, FreeValenceOrderV1::Single],
                    &mut sites,
                )?;
            }
        }
        OxamideFragment::OxalylBisAzanylylidene => {
            for nitrogen in &nitrogens {
                set_nitrogen_free_valences(
                    &mut graph,
                    *nitrogen,
                    &[FreeValenceOrderV1::Double],
                    &mut sites,
                )?;
            }
        }
    }
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 { sites })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn generated_oxamide_fragment(
    graph: &ChemicalGraphV1,
) -> Result<Option<OxamideFragment>, NamingFailure> {
    for &fragment in OXAMIDE_FRAGMENTS {
        if graph
            .is_isomorphic_to(&generated_oxamide_fragment_graph(fragment)?)
            .map_err(invalid)?
        {
            return Ok(Some(fragment));
        }
    }
    Ok(None)
}

fn generated_oxamide_fragment_from_name(name: &str) -> Option<OxamideFragment> {
    OXAMIDE_FRAGMENTS
        .iter()
        .copied()
        .find(|fragment| generated_oxamide_fragment_name(*fragment) == name)
}

fn generated_oxamide_fragment_result(fragment: OxamideFragment) -> NamingResult {
    let name = generated_oxamide_fragment_name(fragment);
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.1.1.4.5.generated.{name}"),
            source_section: if matches!(
                fragment,
                OxamideFragment::Oxamoylamino | OxamideFragment::Oxamoylimino
            ) {
                "P-66.1.1.4.5.1"
            } else {
                "P-66.1.1.4.5.2"
            }
            .into(),
            summary: "selected the connectivity-specific oxamide-derived prefix from the explicit nitrogen free-valence topology".into(),
        }],
        warnings: Vec::new(),
    }
}

fn linear_amido_prefix_names(carbon_count: usize) -> (String, String) {
    let parent = super::p66_primary_amides::linear_primary_monoamide_name(carbon_count);
    let preferred = parent
        .strip_suffix('e')
        .map(|stem| format!("{stem}o"))
        .expect("P-66.1.1.4.3 linear amide ends in e");
    let general = match carbon_count {
        1 => "formylamino".into(),
        2 => "acetylamino".into(),
        _ => format!("{}anoylamino", ALKANE_ROOTS[carbon_count]),
    };
    (preferred, general)
}

fn ring_amido_prefix_names(ring_size: usize) -> (String, String) {
    (
        format!("cyclo{}anecarboxamido", ALKANE_ROOTS[ring_size]),
        format!("cyclo{}anecarbonylamino", ALKANE_ROOTS[ring_size]),
    )
}

fn open_amide_nitrogen(mut graph: ChemicalGraphV1) -> Result<ChemicalGraphV1, NamingFailure> {
    let nitrogen = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.atomic_number == 7 && atom.implicit_hydrogens == 2)
        .ok_or_else(|| invalid("P-66.1.1.4.3 amide has no NH2 attachment nitrogen"))?;
    nitrogen.implicit_hydrogens -= 1;
    let atom = nitrogen.id.clone();
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn linear_amido_prefix_graph(carbon_count: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    open_amide_nitrogen(
        crate::smiles::parse_smiles(&format!("{}(=O)N", "C".repeat(carbon_count)))
            .map_err(invalid)?,
    )
}

fn ring_amido_prefix_graph(ring_size: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    open_amide_nitrogen(
        crate::smiles::parse_smiles(&format!(
            "C1{}1C(=O)N",
            "C".repeat(ring_size.saturating_sub(1))
        ))
        .map_err(invalid)?,
    )
}

fn generated_amido_prefix_names(
    graph: &ChemicalGraphV1,
) -> Result<Option<(String, String)>, NamingFailure> {
    for carbon_count in 1..ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&linear_amido_prefix_graph(carbon_count)?)
            .map_err(invalid)?
        {
            return Ok(Some(linear_amido_prefix_names(carbon_count)));
        }
    }
    for ring_size in 3..ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&ring_amido_prefix_graph(ring_size)?)
            .map_err(invalid)?
        {
            return Ok(Some(ring_amido_prefix_names(ring_size)));
        }
    }
    Ok(None)
}

fn parse_generated_amido_prefix_name(
    name: &str,
    kind: NameKind,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for carbon_count in 1..ALKANE_ROOTS.len() {
        let names = linear_amido_prefix_names(carbon_count);
        let candidate = match kind {
            NameKind::Preferred => names.0,
            NameKind::Systematic => names.1,
            _ => continue,
        };
        if name == candidate {
            return linear_amido_prefix_graph(carbon_count).map(Some);
        }
    }
    for ring_size in 3..ALKANE_ROOTS.len() {
        let names = ring_amido_prefix_names(ring_size);
        let candidate = match kind {
            NameKind::Preferred => names.0,
            NameKind::Systematic => names.1,
            _ => continue,
        };
        if name == candidate {
            return ring_amido_prefix_graph(ring_size).map(Some);
        }
    }
    Ok(None)
}

fn generated_amido_result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if kind == NameKind::Preferred {
                "en.iupac2013.p66.1.1.4.3.amido.generated"
            } else {
                "en.iupac2013.p66.1.1.4.3.acylamino.general.generated"
            }
            .into(),
            source_section: "P-66.1.1.4.3".into(),
            summary: if kind == NameKind::Preferred {
                "removed hydrogen from the amide nitrogen and changed the complete amide ending to amido or carboxamido"
            } else {
                "represented the same open nitrogen topology by the permitted acylamino alternative"
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let (section, method, summary) = match source.method {
        Method::AmidoPreferred => (
            "P-66.1.1.4.3",
            "amido",
            "changed the complete amide suffix to amido or carboxamido for a subordinate N-attached amide group",
        ),
        Method::AcylaminoGeneral => (
            "P-66.1.1.4.3",
            "acylamino-general",
            "recognized the acylamino construction as the displayed general alternative to the preferred amido prefix",
        ),
        Method::AzanediylOrImino => (
            "P-66.1.1.4.4",
            "azanediyl-imino",
            "combined the acyl group with azanediyl for divalent nitrogen or imino for trivalent nitrogen",
        ),
        Method::OxamoylImino => (
            "P-66.1.1.4.5.1",
            "oxamoylimino",
            "used the preferred oxamoylimino prefix for the trivalent oxamide-derived group",
        ),
        Method::OxamideMultiplicative => (
            "P-66.1.1.4.5.2",
            "oxamide-multiplicative",
            "kept oxamide as the preferred parent instead of a concatenated oxalylbis(azanediyl) multiplicative prefix",
        ),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.1.1.4.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-66.1.1.4.3-.5 amide prefixes".into(),
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_source_name_has_a_valid_graph_route() {
        for source in SOURCE_NAMES {
            let parsed = parse_p66_1_1_4_3_5(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert_eq!(
                name_with_kind(&parsed.graph, source.kind).unwrap().kind,
                source.kind
            );
        }
    }
}
