//! Shared English N-group grammar. Interpretation and PIN selection are separate.
use super::organic_parser::{
    MononuclearSubstituentAst, OrganicNameAst, OrganicPrefixAst, OrganicPrincipalAst,
};
use super::plan::ParentFamily;
use crate::{NamingFailure, graph::FreeValenceOrderV1};

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum AmineNSubstituentAst {
    /// P-66.1.1.4.3/P-66.1.2: actual carbonyl attachment, not an alkyl.
    Acyl {acid:Box<OrganicNameAst>},
    /// P-65.1.3.4/P-68.3.1.1.1: actual N-OH and N-O-R attachments.
    Hydroxy,
    Silyl,
    Nitroso,
    Oxy {unit:Box<MononuclearSubstituentAst>},
    /// P-68.3.1.1.1.2/.5: actual N-O-C(=O), distinct from N-C acyl.
    Acyloxy {source:Box<super::functional_acyl::ParsedFunctionalAcyl>},
    /// P-66.1.1.3: source attachment to one actual indexed amide N.
    Located {site:usize, primes:usize, child:Box<AmineNSubstituentAst>},
    Alkyl {
        carbons: usize,
    },
    Phenyl,
    CarbonRing {
        carbons: usize,
        aromatic: bool,
        parent_multiple_bonds:Vec<(usize,crate::graph::BondKind)>,
        prefixes: Vec<OrganicPrefixAst>,
    },
    Hydrocarbyl {
        carbons: usize,
        attachment_locant: usize,
        parent_multiple_bonds:Vec<(usize,crate::graph::BondKind)>,
        prefixes: Vec<OrganicPrefixAst>,
    },
}
fn invalid(message: &str) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}
fn unsupported(message: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: message.into(),
        rule_area: "P-62/P-16 N-residue grammar".into(),
    }
}
// P-29.3.2.1/P-62.2.2: the same actual carbon-prefix vocabulary is used
// on N and mononuclear parents; unsupported free-valence orders are not erased.
struct ResidueWord {
    node: AmineNSubstituentAst,
    general_form: bool,
    syntax_qualified: bool,
}
fn residue_word(word: &str) -> Result<Option<ResidueWord>, NamingFailure> {
    // P-68.3.1.1.1.1/.3: preserve the actual oxygen carrier instead
    // of projecting an O-bound carbon residue onto the nitrogen itself.
    if word=="silanyl" {return Ok(Some(ResidueWord {node:AmineNSubstituentAst::Silyl,general_form:true,syntax_qualified:true}));}
    if word=="silyl" {return Ok(Some(ResidueWord {node:AmineNSubstituentAst::Silyl,general_form:false,syntax_qualified:true}));}
    if word=="hydroxy" {return Ok(Some(ResidueWord {node:AmineNSubstituentAst::Hydroxy,general_form:false,syntax_qualified:true}));}
    let (open,close)=super::plan::derived_residue_marks(word);
    let framed=format!("{open}{word}{close}");
    // The enclosing N-group owns its outer marks. Supply that context to
    // the shared ester token without turning a missing virtual frame into
    // an intrinsic General property of the actual acyl component.
    // P-65.6.3.2.3: the N-bound unit must itself end in oxy.
    // A child such as (acetyloxy)methyl attaches through carbon.
    if word.ends_with("oxy") {
        for source in [framed.as_str(),word] {
            if let Some(p)=super::plan::ester_prefix::parse_token(source,true)? {
                if p.tail.is_empty()&&p.count==1 {
                    if let super::plan::ester_prefix::SourceUnit::Acyloxy(acyl)=p.unit {
                        return Ok(Some(ResidueWord {node:AmineNSubstituentAst::Acyloxy {source:Box::new(acyl)},general_form:p.general,syntax_qualified:p.qualified}));
                    }
                }
            }
        }
    }
    for source in [word,framed.as_str()] {
        if let Some(p)=super::plan::chalcogen_residue::parse_token(source,false)? {
            if p.tail.is_empty()&&p.count==1&&p.atomic_number==8 {
                return Ok(Some(ResidueWord {node:AmineNSubstituentAst::Oxy {unit:Box::new(p.unit)},general_form:p.general,syntax_qualified:p.qualified}));
            }
        }
    }
    // P-65.1.7/P-66: retain the typed acid-reference AST for an N-acyl.
    if let Some(parsed)=super::p65_acyl_classes::parse_mapped_monoacyl(word)? {
        let qualified=parsed.qualified&&super::plan::amido_prefix::acyl_source_qualified(&parsed.acid_ast)?;
        return Ok(Some(ResidueWord {node:AmineNSubstituentAst::Acyl {acid:Box::new(parsed.acid_ast)},general_form:parsed.general,syntax_qualified:qualified}));
    }
    let Some(parsed) = super::organic_parser::parse_carbon_residue_word(word)? else {
        return Ok(None);
    };
    let node = match parsed.unit {
        MononuclearSubstituentAst::Phenyl => AmineNSubstituentAst::Phenyl,
        // P-62.2.3/P-57.1.5: retain the entire rooted ring and its prefixes.
        MononuclearSubstituentAst::CarbonRing {carbons,aromatic,parent_multiple_bonds,prefixes} =>
            AmineNSubstituentAst::CarbonRing {carbons,aromatic,parent_multiple_bonds,prefixes},
        MononuclearSubstituentAst::Hydrocarbyl {
            carbons,
            attachment_locant,
            parent_multiple_bonds,
            order: FreeValenceOrderV1::Single,
            prefixes,
        } => {
            if prefixes.is_empty() && parent_multiple_bonds.is_empty() && attachment_locant == 1 {
                AmineNSubstituentAst::Alkyl { carbons }
            } else {
                AmineNSubstituentAst::Hydrocarbyl {
                    carbons,
                    attachment_locant,
                    parent_multiple_bonds,
                    prefixes,
                }
            }
        }
        _ => return Ok(None),
    };
    Ok(Some(ResidueWord {
        node,
        general_form: parsed.general_form,
        syntax_qualified: parsed.syntax_qualified,
    }))
}
fn simple_head(text: &str) -> Option<&str> {
    let mut best = None;
    let mut consider = |size| {
        if best.is_none_or(|n| size > n) {
            best = Some(size);
        }
    };
    // P-66.1.1.4.5.1: bare oxamoyl is one retained acyl token.
    for word in ["formyl","acetyl","benzoyl","oxalo","oxamoyl","nitroso","hydroxy","silyl","silanyl","methoxy","ethoxy","propoxy","butoxy","phenoxy","tert-butoxy","tert-butyl", "phenyl", "isopropyl", "methanyl", "ethenyl", "ethynyl", "allyl", "vinyl", "isopropenyl", "benzyl"] {
        if text.starts_with(word) {
            consider(word.len());
        }
    }
    // P-21.2.1/P-57.1.5: lexical carbon roots have no private C20 bound.
    // Recognize only a complete simple token; compound groups use enclosure.
    for (end, _) in text.match_indices("yl") {
        let word = &text[..end + 2];
        let head = word.strip_suffix("yl").unwrap();
        let root = head.strip_prefix("cyclo").unwrap_or(head);
        let simple = super::alkane::parse_alkane_root(root).is_some()
            || root.strip_suffix("an").is_some_and(|s| super::alkane::parse_alkane_root(s).is_some())
            || root.split_once("an-").is_some_and(|(s,n)|
                super::alkane::parse_alkane_root(s).is_some() && !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()));
        let acyl_simple=head.strip_suffix("ano").is_some_and(|r|super::alkane::parse_alkane_root(r).is_some())
            || head.strip_suffix("anecarbon").and_then(|r|r.strip_prefix("cyclo")).is_some_and(|r|super::alkane::parse_alkane_root(r).is_some());
        if simple||acyl_simple {consider(word.len());}
        // The complete oxygen-carried acyl token must outlive its inner yl.
        if (acyl_simple||matches!(word,"formyl"|"acetyl"|"benzoyl"))&&text[word.len()..].starts_with("oxy") {consider(word.len()+3);}
    }
    best.map(|len| &text[..len])
}
// P-29.2/P-62: share an actual single-valence source group when
// allocating an exhaustive modifier across both N and C sites.
pub(crate) fn source_carbon_group(word:&str)->Result<Option<AmineNSubstituentAst>,NamingFailure> {
    Ok(residue_word(word)?.map(|r|r.node))
}
fn enclosed(text:&str)->Result<(&str,&str),NamingFailure> {
    amino_enclosure(text)?.ok_or_else(||invalid("missing N group enclosure"))
}

fn multiplier(text: &str) -> Option<(usize, &str, &str)> {
    // P-16.3.4/.5: tris precedes tri lexically, while a full tridecyl
    // token is recognized as a single simple root before this function.
    (2..=4)
        .flat_map(|n| {
            [
                super::fundamentals::complex_numerical_term(n),
                super::fundamentals::basic_numerical_term(n),
            ]
            .into_iter()
            .filter_map(move |s| s.ok().map(|s| (n, s)))
        })
        .filter_map(|(n, s)| text.strip_prefix(&s).map(|tail| (s.len(), n, tail)))
        .max_by_key(|(len, _, _)| *len)
        .map(|(len, n, tail)| (n, &text[..len], tail))
}
// P-16.3.4/.5/P-16.5: a multiplier is source syntax, not merely a count.
// Keep the original term and enclosure until typed residue qualification.
fn qualified_group_word(
    node: &AmineNSubstituentAst,
    word: &str,
    count: usize,
    term: Option<&str>,
    framed: bool,
) -> bool {
    // P-68.2.5 p.743 distinguishes bis(silanyl) from disilyl.
    if matches!(node,AmineNSubstituentAst::Silyl)&&word=="silanyl"&&count>1 {
        return framed&&term==super::fundamentals::complex_numerical_term(count).ok().as_deref();
    }
    let compound =
        !matches!(word,"tert-butyl"|"benzyl") && match node {
            AmineNSubstituentAst::Acyl {acid}=>if let Some(children)=super::plan::carbamoyl_prefix::oxamoyl_ast_children(acid).filter(|_|!acid.general_form&&!acid.unqualified_syntax) {!children.is_empty()}else{(!super::plan::amido_prefix::is_oxalo_acid_ast(acid)||acid.general_form||acid.unqualified_syntax)&&(!acid.prefixes.is_empty()||!acid.parent_multiple_bonds.is_empty())},
            AmineNSubstituentAst::Acyloxy {..}=>true,
            AmineNSubstituentAst::Oxy {unit}=>match unit.as_ref() {
                MononuclearSubstituentAst::Hydrocarbyl {prefixes,attachment_locant,parent_multiple_bonds,..}=>!prefixes.is_empty()||*attachment_locant!=1||!parent_multiple_bonds.is_empty(),
                MononuclearSubstituentAst::CarbonRing {prefixes,..}=>!prefixes.is_empty(),_=>false,
            },
            AmineNSubstituentAst::Hydrocarbyl {prefixes,..}|AmineNSubstituentAst::CarbonRing {prefixes,..}=>!prefixes.is_empty(),
            _=>false,
        };
    // P-66.1.2/P-16.3.4: an unsubstituted cycloalkanecarbonyl
    // retains its implicit attachment position when multiplied (di(...)).
    // P-16.3.5(a): real ring substitution instead makes a compound
    // acyl unit, with bis/tris and its complete enclosure.
    if !compound&&matches!(node,AmineNSubstituentAst::Acyl {acid} if acid.family==ParentFamily::SaturatedCarbonRing) {
        let expected=if count==1 {None}else{super::fundamentals::basic_numerical_term(count).ok()};
        return framed&&(count==1&&term.is_none()||count>1&&term==expected.as_deref());
    }
    super::orthography::qualified_carbon_group_word(word, compound, count, term, framed)
}
// P-16.6.2/P-62.2.2: a typed N-locant list with simple or enclosed
// compound residues. A source count error is distinct from unsupported grammar.
pub(crate) struct ParsedNPrefixUnits<'a> {
    pub tail: &'a str,
    pub nodes: Vec<AmineNSubstituentAst>,
    pub carbon_prefixes: Vec<OrganicPrefixAst>,
    pub citation_words: Vec<String>,
    pub syntax_qualified: bool,
    pub general_form: bool,
}
// P-14.3.5/P-62: mixed numeric/N lists retain their original order as
// source syntax, even when N is not written first.
pub(crate) fn starts_n_locant_unit(body:&str)->bool {
    body.split_once('-').is_some_and(|(ls,_)|ls.split(',').any(|l|l.starts_with('N')))
}
// Superscripts and prime placement are source syntax; an ASCII or historical
// prime-after-index spelling still supplies a site, without borrowing PIN.
pub(crate) fn indexed_n_locant(text:&str)->Option<(usize,usize,bool)> {
    let rest=text.strip_prefix('N')?;
    let core=rest.trim_matches(['′','\'']);
    if core.is_empty(){return None;}
    let digits=core.chars().map(|c|match c {'⁰'=>Some('0'),'¹'=>Some('1'),'²'=>Some('2'),'³'=>Some('3'),'⁴'=>Some('4'),'⁵'=>Some('5'),'⁶'=>Some('6'),'⁷'=>Some('7'),'⁸'=>Some('8'),'⁹'=>Some('9'),_ if c.is_ascii_digit()=>Some(c),_=>None}).collect::<Option<String>>()?;
    let site=digits.parse::<usize>().ok().filter(|n|*n>0)?;
    let primes=rest.chars().filter(|c|matches!(c,'′'|'\'')).count();
    let canonical=indexed_n_word(site,primes);
    Some((site,primes,text==canonical))
}
pub(crate) fn indexed_n_word(site:usize,primes:usize)->String {
    let digits=site.to_string().chars().map(|c|['⁰','¹','²','³','⁴','⁵','⁶','⁷','⁸','⁹'][c.to_digit(10).unwrap() as usize]).collect::<String>();
    format!("N{}{digits}","′".repeat(primes))
}
// P-29.2/P-62.2.3: the very same R AST can be attached to N or C.
pub(super) fn carbon_node(node:&AmineNSubstituentAst)->Option<super::organic_parser::MononuclearSubstituentAst> {
    Some(match node {
        AmineNSubstituentAst::Acyl {..}|AmineNSubstituentAst::Acyloxy {..}|AmineNSubstituentAst::Nitroso|AmineNSubstituentAst::Hydroxy|AmineNSubstituentAst::Silyl|AmineNSubstituentAst::Oxy {..}=>return None,
        AmineNSubstituentAst::Located {child,..}=>return carbon_node(child),
        AmineNSubstituentAst::Phenyl=>MononuclearSubstituentAst::Phenyl,
        AmineNSubstituentAst::CarbonRing {carbons,aromatic,parent_multiple_bonds,prefixes}=>MononuclearSubstituentAst::CarbonRing {carbons:*carbons,aromatic:*aromatic,parent_multiple_bonds:parent_multiple_bonds.clone(),prefixes:prefixes.clone()},
        AmineNSubstituentAst::Alkyl {carbons}=>MononuclearSubstituentAst::Hydrocarbyl {carbons:*carbons,attachment_locant:1,parent_multiple_bonds:vec![],order:FreeValenceOrderV1::Single,prefixes:vec![]},
        AmineNSubstituentAst::Hydrocarbyl {carbons,attachment_locant,parent_multiple_bonds,prefixes}=>MononuclearSubstituentAst::Hydrocarbyl {carbons:*carbons,attachment_locant:*attachment_locant,parent_multiple_bonds:parent_multiple_bonds.clone(),order:FreeValenceOrderV1::Single,prefixes:prefixes.clone()},
    })
}
// P-14.5.1/.2/.4: return the supplied complete group words, before outer
// multiplication, alongside their typed chemical nodes. The caller keeps the
// N and carbon units in one original citation sequence.
pub(crate) fn n_units(body: &str) -> Result<ParsedNPrefixUnits<'_>, NamingFailure> {
    suffix_n_units(body,false)
}
pub(crate) fn suffix_n_units(mut body:&str,polyamine:bool)->Result<ParsedNPrefixUnits<'_>,NamingFailure> {
    let mut nodes = Vec::new();
    let mut carbon_prefixes=Vec::new();
    let mut citation_words = Vec::new();
    let mut qualified = true;
    let mut general_form = false;
    while starts_n_locant_unit(body) {
        let (locants, mut rest) = body
            .split_once('-')
            .ok_or_else(|| invalid("N locants lack separator"))?;
        let locants = locants.split(',').collect::<Vec<_>>();
        let count = locants.len();
        if locants.iter().any(|a| *a != "N" && indexed_n_locant(a).is_none() && a.parse::<usize>().is_err()) {
            return Err(unsupported(
                "multiple N-site identities require polyamine grammar",
            ));
        }
        let typed=locants.iter().map(|l|if *l=="N" {Ok(super::fundamentals::Locant::ItalicElement("N".into()))}else{
            if let Some((site,primes,canonical))=indexed_n_locant(l) {
                qualified &= canonical || polyamine && **l==format!("N{site}{}", "'".repeat(primes));
                return Ok(super::fundamentals::Locant::Composite(indexed_n_word(site,primes)));
            }
            let site=l.parse::<usize>().map_err(|_|invalid("invalid mixed C/N locant"))?;
            if site==0 {return Err(invalid("zero carbon locant"));}
            qualified &= *l==site.to_string();Ok(super::fundamentals::Locant::Arabic(site))
        }).collect::<Result<Vec<_>,NamingFailure>>()?;
        qualified &= typed.windows(2).all(|w|super::general::compare_typed_locant_sets(&w[..1],&w[1..]).is_ok_and(|o|!o.is_gt()));
        let mut term = None;
        if count > 1 {
            let Some((n, token, tail)) = super::orthography::source_multipliers(rest).into_iter().filter(|(n,_)|*n>1).max_by_key(|(_,term)|term.len()).and_then(|(n,token)|rest.strip_prefix(token).map(|tail|(n,token,tail))) else {
                return Err(invalid("N locants lack their matching multiplier"));
            };
            if n != count {
                return Err(invalid("N locants and multiplier count disagree"));
            }
            term = Some(token);
            rest = tail;
        }
        let framed = rest.starts_with(['(', '[', '{']);
        let (word, tail) = if framed {
            enclosed(rest)?
        } else {
            let Some(word) = simple_head(rest) else {
                return Err(unsupported(
                    "N residue outside the migrated carbon-prefix grammar",
                ));
            };
            (word, &rest[word.len()..])
        };
        let Some(source) = residue_word(word)? else {
            return Err(unsupported(
                "N residue is not a supported actual single-valence carbon group",
            ));
        };
        general_form |= source.general_form;
        // P-16.5: nested marks increase round -> square -> curly.
        if framed {qualified &= rest.starts_with(super::plan::derived_residue_marks(word).0);}
        qualified &= source.syntax_qualified
            && qualified_group_word(&source.node, word, count, term, framed);
        let node = source.node;
        citation_words.push(word.into());
        for locant in &locants {
            if *locant=="N" {nodes.push(node.clone());}
            else if let Some((site,primes,_))=indexed_n_locant(locant) {nodes.push(AmineNSubstituentAst::Located {site,primes,child:Box::new(node.clone())});}
        }
        for locant in &typed {if let super::fundamentals::Locant::Arabic(site)=locant {
            // P-14.3.5/P-68: mixed C/N locants retain the same actual
            // substituent, including its oxygen carrier on a carbon site.
            carbon_prefixes.push(match &node {
                AmineNSubstituentAst::Acyl {acid}=>OrganicPrefixAst::Acyl {locant:*site,source:Box::new(super::functional_acyl::oxo_source_from_acid_ast(acid)?),citation_word:word.into()},
                AmineNSubstituentAst::Hydroxy=>OrganicPrefixAst::Hydroxy {locant:*site},
                AmineNSubstituentAst::Acyloxy {source}=>OrganicPrefixAst::Acyloxy {locant:*site,source:source.clone(),citation_word:word.into()},
                AmineNSubstituentAst::Oxy {unit}=>OrganicPrefixAst::ChalcogenEther {locant:*site,atomic_number:8,unit:unit.clone(),citation_word:word.into()},
                _=>OrganicPrefixAst::CarbonChild {locant:*site,unit:Box::new(carbon_node(&node).ok_or_else(||unsupported("N unit cannot project to carbon"))?),citation_word:word.into()},
            });
        }}
        // P-16.2.4.1(a/b)/P-16.6.2: a following locant needs a
        // separator. An unlocanted prefix (including exhaustive substitution)
        // joins directly, even after an enclosed N group. A final '-' dangles.
        // These source properties cannot invalidate known connectivity.
        if !tail.is_empty() {
            let next = tail.strip_prefix('-').unwrap_or(tail);
            let locanted = next.as_bytes().first().is_some_and(u8::is_ascii_digit)
                || starts_n_locant_unit(next);
            qualified &= !next.is_empty() && (tail.starts_with('-') == locanted);
        }
        body = tail.strip_prefix("-N").map(|_| &tail[1..]).unwrap_or(tail);
    }
    Ok(ParsedNPrefixUnits {
        tail: body,
        nodes,
        carbon_prefixes,
        citation_words,
        syntax_qualified: qualified,
        general_form,
    })
}
// P-62.2.1.2/.2.1/P-62.6.1: all supplied groups are interpreted before
// any senior-parent decision. The chosen reference only assembles connectivity.
// P-62.2.2/P-16: common source group stream for N parents and amino
// prefixes, with actual R nodes and separate source qualifications.
pub(crate) struct ParsedGroupUnits {
    pub nodes: Vec<AmineNSubstituentAst>,
    pub syntax_qualified: bool,
    pub general_form: bool,
    pub citation_words: Vec<String>,
}
// P-13/P-16.5: a caller with exactly one actual modifier port may
// interpret one complete elementary residue without its required frame.
// Preserve its graph/AST; missing source marks do not acquire PIN syntax.
pub(crate) fn single_unframed_group(word:&str)->Result<Option<ParsedGroupUnits>,NamingFailure> {
    Ok(residue_word(word)?.map(|source| {
        let syntax_qualified=source.syntax_qualified&&qualified_group_word(&source.node,word,1,None,false);
        ParsedGroupUnits {nodes:vec![source.node],citation_words:vec![word.into()],syntax_qualified,general_form:source.general_form}
    }))
}
pub(crate) fn group_units(rest: &str, capacity: usize) -> Result<Option<ParsedGroupUnits>, NamingFailure> {
    parse_group_units(rest,capacity,false)
}
fn parse_group_units(mut rest:&str, capacity:usize, subordinate:bool)->Result<Option<ParsedGroupUnits>,NamingFailure> {
    let mut groups = Vec::new();
    let mut citation_words=Vec::new();
    let mut general_form = false;
    let mut known = true;
    let mut previous: Option<String> = None;
    let mut units = 0;
    while !rest.is_empty() {
        let mut count = 1;
        let mut term = None;
        if !rest.starts_with(['(', '[', '{']) && simple_head(rest).is_none() {
            let Some((n, token, tail)) = multiplier(rest) else {
                return Ok(None);
            };
            count = n;
            term = Some(token);
            rest = tail;
        }
        let framed = rest.starts_with(['(', '[', '{']);
        let (word, tail) = if framed {
            enclosed(rest)?
        } else {
            let Some(word) = simple_head(rest) else {
                return Ok(None);
            };
            (word, &rest[word.len()..])
        };
        // P-61.5.2 vs P-67.1.2.6.3. The additional N is an
        // N-bound prefix only inside an explicitly subordinate group.
        let source=if subordinate && word=="nitroso" {
            Some(ResidueWord {node:AmineNSubstituentAst::Nitroso,general_form:false,syntax_qualified:true})
        }else{residue_word(word)?};
        let Some(source) = source else {
            return Ok(None);
        };
        if groups.len() + count > capacity {
            return Err(invalid(
                "general N-group count exceeds actual nitrogen valence",
            ));
        }
        general_form |= source.general_form;
        if framed {known &= rest.starts_with(super::plan::derived_residue_marks(word).0);}
        known &= source.syntax_qualified
            && qualified_group_word(&source.node, word, count, term, framed);
        let node = source.node;
        // P-62.2.2/P-16.5.1.3/.5: preserve interpretable but unqualified
        // noncanonical order/enclosure separately from allowed general forms.
        if units > 0 && !framed {
            known = false
        }
        if previous
            .as_ref()
            .is_some_and(|p| super::preferred::compare_iupac_alphanumerical_names(p, word).is_gt())
        {
            known = false
        }
        previous = Some(word.into());
        citation_words.push(word.into());
        groups.extend((0..count).map(|_| node.clone()));
        units += 1;
        rest = tail;
    }
    if groups.is_empty() {
        return Ok(None);
    }
    Ok(Some(ParsedGroupUnits {
        nodes: groups,
        syntax_qualified: known,
        general_form,
        citation_words,
    }))
}
pub(crate) fn general_amine_ast(
    name: &str,
    charge: i16,
) -> Result<Option<OrganicNameAst>, NamingFailure> {
    let (mut rest, parent_amine, quaternary) = if charge == 0 {
        if let Some(s) = name.strip_suffix("azane") {
            (s, false, false)
        } else if let Some(s) = name.strip_suffix("amine") {
            (s, true, false)
        } else {
            return Ok(None);
        }
    } else {
        if let Some(s) = name.strip_suffix("azanium") {
            (s, false, false)
        } else if let Some(s) = name.strip_suffix("ammonium") {
            (s, false, true)
        } else {
            return Ok(None);
        }
    };
    let original = rest;
    let mut outer = false;
    if parent_amine && rest.starts_with('(') {
        if let Ok((word, tail)) = enclosed(rest) {
            if tail.is_empty() && residue_word(word)?.is_none() {
                rest = word;
                outer = true;
            }
        }
    }
    let Some(parsed) = group_units(rest, if charge == 0 { 3 } else { 4 })? else {
        return Ok(None);
    };
    let mut groups = parsed.nodes;
    let mut known = parsed.syntax_qualified;
    if groups.is_empty() || (quaternary && groups.len() != 4) {
        return Ok(None);
    }
    // P-62.2.2.1: bare diethylamine/triethylamine are deprecated; structure
    // may still be read but it is not awarded general-use qualification.
    if parent_amine && groups.len() > 1 && !outer && !original.contains('(') {
        known = false
    }
    let index = groups
        .iter()
        .position(|g| matches!(g, AmineNSubstituentAst::Phenyl))
        .unwrap_or(0);
    let parent = groups.remove(index);
    let (family, carbons, prefixes, locant, parent_multiple_bonds) = match parent {
        AmineNSubstituentAst::Acyl {..}|AmineNSubstituentAst::Acyloxy {..}|AmineNSubstituentAst::Located {..}|AmineNSubstituentAst::Nitroso|AmineNSubstituentAst::Hydroxy|AmineNSubstituentAst::Silyl|AmineNSubstituentAst::Oxy {..}=>return Ok(None),
        AmineNSubstituentAst::Phenyl => (ParentFamily::AnilineParent, 6, vec![], 1, vec![]),
        // P-62.2.1.2/.2.1: this parent projects the supplied connectivity;
        // the General source method does not assert a preferred parent choice.
        AmineNSubstituentAst::CarbonRing {carbons,aromatic,parent_multiple_bonds,prefixes} =>
            (if aromatic {ParentFamily::BenzeneParent}else if parent_multiple_bonds.is_empty(){ParentFamily::SaturatedCarbonRing}else{ParentFamily::UnsaturatedCarbonRing},carbons,prefixes,1,parent_multiple_bonds),
        AmineNSubstituentAst::Alkyl { carbons } => {
            (ParentFamily::SaturatedCarbonChain, carbons, vec![], 1, vec![])
        }
        AmineNSubstituentAst::Hydrocarbyl {
            carbons,
            attachment_locant,
            parent_multiple_bonds,
            prefixes,
        } => (
            if parent_multiple_bonds.is_empty() {ParentFamily::SaturatedCarbonChain}else{ParentFamily::UnsaturatedCarbonChain},
            carbons,
            prefixes,
            attachment_locant,
            parent_multiple_bonds,
        ),
    };
    Ok(Some(OrganicNameAst {
            carbonyl_spelling:None,
        // P-62.2.2.1: this graph projection is not a selected carbon parent.
        source_method:super::organic_parser::OrganicSourceMethod::NitrogenParentPrefixes,
        family,
        carbons,
        parent_multiple_bonds,
        principal: OrganicPrincipalAst::Amine { locant },
        prefixes,
        nitrogen_children: groups,
        general_form: known,
        unqualified_syntax: !known,
    }))
}

pub(crate) struct ParsedAminoPrefix<'a> {
    pub tail: &'a str,
    pub count: usize,
    pub children: Vec<AmineNSubstituentAst>,
    pub citation_word: String,
    pub syntax_qualified: bool,
    pub general_form: bool,
}

// P-16.5: read balanced nested source enclosures; their contents are
// interpreted by the shared residue grammar, never by a name generator.
fn amino_enclosure(text: &str) -> Result<Option<(&str, &str)>, NamingFailure> {
    let Some(first) = text.chars().next().filter(|c| matches!(c, '(' | '[' | '{')) else {
        return Ok(None);
    };
    let mut stack = vec![first];
    for (i, c) in text.char_indices().skip(1) {
        match c {
            '(' | '[' | '{' => stack.push(c),
            ')' | ']' | '}' => {
                let expected = match c {
                    ')' => '(',
                    ']' => '[',
                    _ => '{',
                };
                if stack.pop() != Some(expected) {
                    return Err(invalid("mismatched amino prefix enclosure"));
                }
                if stack.is_empty() {
                    return Ok(Some((&text[1..i], &text[i + 1..])));
                }
            }
            _ => (),
        }
    }
    Err(invalid("unterminated amino prefix enclosure"))
}

// P-62.2.3/P-16.3.5/P-16.5.1.1: source groups before amino carry
// their own typed residues. Anilino is preferred; phenylamino/azanyl are
// General alternatives. Source spelling qualification stays independent.
pub(crate) fn amino_prefix_token(
    text: &str,
    later_simple: bool,
) -> Result<Option<ParsedAminoPrefix<'_>>, NamingFailure> {
    for count in 1..=20 {
        let terms = if count == 1 {
            vec![String::new()]
        } else {
            vec![
                super::fundamentals::complex_numerical_term(count)
                    .map_err(|_| unsupported("amino multiplicity"))?,
                super::fundamentals::basic_numerical_term(count)
                    .map_err(|_| unsupported("amino multiplicity"))?,
            ]
        };
        for term in terms {
            let Some(rest) = text.strip_prefix(&term) else {
                continue;
            };
            let framed = amino_enclosure(rest)?;
            let (word, tail) = if let Some(pair) = framed {
                pair
            } else {
                let end = ["anilino", "amino", "azanyl"]
                    .iter()
                    .filter_map(|suffix| rest.find(suffix).map(|i| i + suffix.len()))
                    // P-16.3/.5: a suffix inside an outer bis(...) unit
                    // is not the end of an unframed count1 component.
                    .filter(|&end| {
                        let s = &rest[..end];
                        s.matches('(').count() == s.matches(')').count()
                            && s.matches('[').count() == s.matches(']').count()
                            && s.matches('{').count() == s.matches('}').count()
                    })
                    .min();
                let Some(end) = end else {
                    continue;
                };
                (&rest[..end], &rest[end..])
            };
            if word == "amino" {
                continue;
            }
            let (children, mut qualified, general) =
                if let Some(before) = word.strip_suffix("anilino") {
                    if before.is_empty() {
                        (vec![AmineNSubstituentAst::Phenyl], true, false)
                    } else {
                        let parsed = match super::organic_parser::anilino_children(before) {
                            Ok(Some(p)) => p,
                            Ok(None) => continue,
                            Err(NamingFailure::Unsupported { .. }) => continue,
                            Err(e) => return Err(e),
                        };
                        parsed
                    }
                } else {
                    let (before, azanyl) = if let Some(s) = word.strip_suffix("amino") {
                        (s, false)
                    } else if let Some(s) = word.strip_suffix("azanyl") {
                        (s, true)
                    } else {
                        continue;
                    };
                    if before.is_empty() {
                        (vec![], true, azanyl)
                    } else {
                        let Some(parsed) = parse_group_units(before, 2, true)? else {
                            continue;
                        };
                        let general = azanyl
                            || parsed.general_form
                            || parsed
                                .nodes
                                .iter()
                                .any(|n| match n {
                                    // P-65.1.7.2.4 retains oxaloamino as
                                    // preferred; ordinary acylamino remains
                                    // P-66.1.1.4.3 method2 General.
                                    AmineNSubstituentAst::Acyl {acid}=>!super::plan::amido_prefix::is_oxalo_acid_ast(acid)&&super::plan::carbamoyl_prefix::oxamoyl_ast_children(acid).is_none(),
                                    AmineNSubstituentAst::Phenyl|AmineNSubstituentAst::CarbonRing {aromatic:true,..}=>true,_=>false,
                                });
                        (parsed.nodes, parsed.syntax_qualified, general)
                    }
                };
            if children.len() > 2 {
                return Err(invalid(
                    "subordinate amino R groups exceed actual N valence",
                ));
            }
            let compound = !children.is_empty() && word != "anilino";
            // P-16.3.5: outer multiplicity belongs to the complete amino
            // component, distinct from inner dimethyl etc.
            let expected = if count == 1 {
                String::new()
            } else if compound {
                super::fundamentals::complex_numerical_term(count).unwrap()
            } else {
                super::fundamentals::basic_numerical_term(count).unwrap()
            };
            // P-16.5.1.3.2: positional enclosure of a later simple
            // amino component is separate from compound-prefix enclosure.
            qualified &= term == expected && framed.is_some()==(compound||later_simple);
            // P-16.5.2.4: these residue enclosures are derived prefixes,
            // not intrinsic ring-name punctuation. Their outer level is square.
            if framed.is_some() {qualified &= rest.starts_with(super::plan::derived_residue_marks(word).0);}
            if !tail.is_empty() {
                let next = tail.strip_prefix('-').unwrap_or(tail);
                let locanted = next.as_bytes().first().is_some_and(u8::is_ascii_digit)
                    || next.starts_with("N-")
                    || next.starts_with("N,");
                qualified &= !next.is_empty() && tail.starts_with('-') == locanted;
            }
            return Ok(Some(ParsedAminoPrefix {
                tail,
                count,
                children,
                citation_word: word.to_owned(),
                syntax_qualified: qualified,
                general_form: general,
            }));
        }
    }
    Ok(None)
}
