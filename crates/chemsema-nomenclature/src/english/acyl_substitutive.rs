//! P-65.1.7.2-.4. General substitutive forms of real acyl sites.
//! Only a ligand on the open carbon can be projected onto the acid AST.
//! A different locant (e.g. 2-oxopropyl) belongs to a carbon substituent.
use super::{
    FunctionalAcylKind as K, NamingFailure, ParsedFunctionalAcyl, apply_kinds,
    parse_mapped_carboacyl, qualify_reference,
};
use crate::english::{
    alkane::parse_alkane_root, preferred::compare_iupac_alphanumerical_names as compare,
};

fn single_site(word: &str, k: K) -> Option<String> {
    let prefix = k.prefix();
    if let Some(stem) = word
        .strip_prefix(prefix)
        .and_then(|s| s.strip_suffix("methyl"))
    {
        if stem.is_empty() {
            return Some("formyl".into());
        }
        if stem == "(phenyl)" {
            return Some("benzoyl".into());
        }
        // P-14.5: the first cited simple prefix is unframed.
        if let Some(unit) = stem.strip_prefix('(').and_then(|s| s.strip_suffix(')')) {
            let (sub, ring) = unit.split_once("cyclo")?;
            let alkyl = sub.strip_prefix("1-")?.strip_suffix("yl")?;
            parse_alkane_root(alkyl)?;
            if !compare(prefix, unit).is_lt() {
                return None;
            }
            let root = ring.strip_suffix("yl")?;
            if parse_alkane_root(root)? >= 3 {
                return Some(format!("{sub}cyclo{root}ane-1-carbonyl"));
            }
        }
    }
    if let Some(pre) = word.strip_suffix(&format!("({prefix})methyl")) {
        let root = pre.strip_prefix("cyclo")?.strip_suffix("yl")?;
        if parse_alkane_root(root)? >= 3 {
            return Some(format!("cyclo{root}anecarbonyl"));
        }
    }
    let label = format!("1-{prefix}");
    let (leading, skeleton) = word.split_once(&label)?;
    if let Some(root) = skeleton.strip_suffix("yl")
        && leading.is_empty()
        && parse_alkane_root(root).is_some_and(|n| n >= 2)
    {
        return Some(format!("{root}anoyl"));
    }
    let parent = skeleton.strip_suffix("-1-yl")?;
    let (root, _) = parent.split_once('-')?;
    if parse_alkane_root(root)? < 3 || !(parent.ends_with("en") || parent.ends_with("yn")) {
        return None;
    }
    if !leading.is_empty() {
        let (locant, branch) = leading.strip_suffix('-')?.split_once('-')?;
        let i = locant.parse::<usize>().ok()?;
        if i < 2 || locant != i.to_string() || !compare(branch, prefix).is_lt() {
            return None;
        }
        parse_alkane_root(branch.strip_suffix("yl")?)?;
    }
    Some(format!(
        "{}{parent}oyl",
        leading.strip_suffix('-').unwrap_or(leading)
    ))
}
fn repeated(word: &str, k: K) -> Option<String> {
    let prefix = k.prefix();
    if let Some(unit) = word.strip_suffix("ethanediyl")
        && unit == format!("di{prefix}")
    {
        return Some("oxalyl".into());
    }
    if let Some((locants, stem)) = word.split_once(&format!("-di{prefix}")) {
        let (parent, sites) = stem.strip_suffix("-diyl")?.split_once('-')?;
        let root = parent.strip_suffix("ane")?;
        let n = parse_alkane_root(root)?;
        if n >= 3 && locants == format!("1,{n}") && sites == locants {
            return Some(format!("{parent}dioyl"));
        }
    }
    if let Some(sites) = word.strip_suffix(&format!("-phenylenebis({prefix}methylene)"))
        && matches!(sites, "1,2" | "1,3" | "1,4")
    {
        return Some(format!("benzene-{sites}-dicarbonyl"));
    }
    if k == K::Oxo
        && let Some(parent) = word
            .strip_suffix("-triyltris(oxomethylene)")
            .or_else(|| word.strip_suffix("-triyltris(carbonyl)"))
    {
        let (chain, locants) = parent.split_once('-')?;
        let n = parse_alkane_root(chain.strip_suffix("ane")?)?;
        let sites = locants
            .split(',')
            .map(|l| l.parse::<usize>().ok())
            .collect::<Option<Vec<_>>>()?;
        if sites.len() == 3
            && sites.iter().all(|l| *l > 0 && *l <= n)
            && sites
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(",")
                == locants
            && sites.windows(2).all(|a| a[0] <= a[1])
        {
            return Some(format!("{parent}-tricarbonyl"));
        }
    }
    None
}
pub(super) fn parse(word: &str) -> Result<Option<ParsedFunctionalAcyl>, NamingFailure> {
    if !word.contains("oxo")
        && !word.contains("imino")
        && !word.contains("hydrazinylidene")
        && !word.contains("carbon")
        && ![K::Thio,K::Seleno,K::Telluro].iter().any(|k|word.contains(k.prefix()))
    {
        return Ok(None);
    }
    if !word.ends_with("yl") && !word.ends_with(')') {
        return Ok(None);
    }
    for k in [K::Oxo, K::Imino, K::Hydrazinylidene,K::Thio,K::Seleno,K::Telluro] {
        let basis = if matches!(k,K::Thio|K::Seleno|K::Telluro) {
            single_site(word,k)
        } else if let Some(r) = word
            .strip_suffix(match k {
                K::Oxo => "carbonyl",
                K::Imino => "carbonimidoyl",
                _ => "carbonohydrazonoyl",
            })
            .and_then(|s| s.strip_prefix("cyclo"))
            .and_then(|s| s.strip_suffix("yl"))
            .filter(|r| parse_alkane_root(r).is_some_and(|n| n >= 3))
        {
            Some(format!("cyclo{r}anecarbonyl"))
        } else {
            single_site(word, k).or_else(|| repeated(word, k))
        };
        let Some(basis) = basis else {
            continue;
        };
        let Some(mut reference) = parse_mapped_carboacyl(&basis)? else {
            return Ok(None);
        };
        reference.general = true;
        reference.compound = true;
        let kinds = vec![k; reference.sites.len()];
        apply_kinds(&mut reference, &kinds)?;
        return Ok(Some(qualify_reference(reference, kinds)));
    }
    Ok(None)
}
