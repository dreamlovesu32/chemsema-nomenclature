//! Direct-source P-65.1.7.2-.5 acyl-group prefixes.

use crate::graph::{FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, RadicalState};
use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Debug)]
pub(crate) struct P6517SourceParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct SourcePrefix {
    name: &'static str,
    hydrogenated_smiles: &'static str,
    attachments: &'static [usize],
    kind: NameKind,
    section: &'static str,
    method: &'static str,
}

const SOURCE_PREFIXES: &[SourcePrefix] = &[
    // P-65.1.7.2.1, PDF p. 588.
    #[cfg(test)]
    general(
        "1-oxoethyl",
        "CC=O",
        &[1],
        "P-65.1.7.2.1",
        "compound-substitutive",
    ),
    #[cfg(test)]
    general(
        "oxomethyl",
        "C=O",
        &[0],
        "P-65.1.7.2.1",
        "compound-substitutive",
    ),
    #[cfg(test)]
    general(
        "oxo(phenyl)methyl",
        "c1ccccc1C=O",
        &[6],
        "P-65.1.7.2.1",
        "compound-substitutive",
    ),
    // P-65.1.7: migrated shared multiacyl role; retain source assertion only.
    #[cfg(test)]
    pref(
        "oxalyl",
        "O=CC=O",
        &[1, 2],
        "P-65.1.7.2.1",
        "retained-prefix",
    ),
    // P-65.1.7: migrated shared multiacyl role; retain source assertion only.
    #[cfg(test)]
    general(
        "ethanedioyl",
        "O=CC=O",
        &[1, 2],
        "P-65.1.7.2.1",
        "systematic-alternative",
    ),
    #[cfg(test)]
    general(
        "dioxoethanediyl",
        "O=CC=O",
        &[1, 2],
        "P-65.1.7.2.1",
        "compound-substitutive",
    ),
    #[cfg(test)]
    pref(
        "oxalo",
        "O=C(O)C=O",
        &[3],
        "P-65.1.7.2.1",
        "retained-prefix",
    ),
    #[cfg(test)]
    general(
        "carboxycarbonyl",
        "O=C(O)C=O",
        &[3],
        "P-65.1.7.2.1",
        "systematic-alternative",
    ),
    // P-65.1.7.2.2, PDF p. 588.
    // P-65.1.7: shared typed functional-acyl operation; source assertion only.
    #[cfg(test)]
    pref(
        "ethanimidoyl",
        "CC=N",
        &[1],
        "P-65.1.7.2.2",
        "systematic-imidoyl",
    ),
    #[cfg(test)]
    general(
        "acetimidoyl",
        "CC=N",
        &[1],
        "P-65.1.7.2.2",
        "retained-alternative",
    ),
    #[cfg(test)]
    general(
        "1-iminoethyl",
        "CC=N",
        &[1],
        "P-65.1.7.2.2",
        "compound-substitutive",
    ),
    // P-65.1.7: shared typed functional-acyl operation; source assertion only.
    #[cfg(test)]
    pref(
        "methanimidoyl",
        "C=N",
        &[0],
        "P-65.1.7.2.2",
        "systematic-imidoyl",
    ),
    #[cfg(test)]
    general(
        "formimidoyl",
        "C=N",
        &[0],
        "P-65.1.7.2.2",
        "retained-alternative",
    ),
    #[cfg(test)]
    general(
        "iminomethyl",
        "C=N",
        &[0],
        "P-65.1.7.2.2",
        "compound-substitutive",
    ),
    // P-65.1.7: shared typed functional-acyl operation; source assertion only.
    #[cfg(test)]
    pref(
        "benzenecarboximidoyl",
        "c1ccccc1C=N",
        &[6],
        "P-65.1.7.2.2",
        "systematic-carboximidoyl",
    ),
    #[cfg(test)]
    general(
        "benzimidoyl",
        "c1ccccc1C=N",
        &[6],
        "P-65.1.7.2.2",
        "retained-alternative",
    ),
    #[cfg(test)]
    general(
        "imino(phenyl)methyl",
        "c1ccccc1C=N",
        &[6],
        "P-65.1.7.2.2",
        "compound-substitutive",
    ),
    // P-65.1.7: shared typed functional-acyl operation; source assertion only.
    #[cfg(test)]
    pref(
        "ethanediimidoyl",
        "N=CC=N",
        &[1, 2],
        "P-65.1.7.2.2",
        "systematic-diimidoyl",
    ),
    #[cfg(test)]
    general(
        "oxalimidoyl",
        "N=CC=N",
        &[1, 2],
        "P-65.1.7.2.2",
        "retained-alternative",
    ),
    #[cfg(test)]
    general(
        "diiminoethanediyl",
        "N=CC=N",
        &[1, 2],
        "P-65.1.7.2.2",
        "compound-substitutive",
    ),
    #[cfg(test)]
    pref(
        "methanehydrazonoyl",
        "C=NN",
        &[0],
        "P-65.1.7.2.2",
        "systematic-hydrazonoyl",
    ),
    #[cfg(test)]
    general(
        "formohydrazonoyl",
        "C=NN",
        &[0],
        "P-65.1.7.2.2",
        "retained-alternative",
    ),
    #[cfg(test)]
    general(
        "hydrazinylidenemethyl",
        "C=NN",
        &[0],
        "P-65.1.7.2.2",
        "compound-substitutive",
    ),
    #[cfg(test)]
    pref(
        "ethanehydrazonoyl",
        "CC=NN",
        &[1],
        "P-65.1.7.2.2",
        "systematic-hydrazonoyl",
    ),
    #[cfg(test)]
    general(
        "acetohydrazonoyl",
        "CC=NN",
        &[1],
        "P-65.1.7.2.2",
        "retained-alternative",
    ),
    #[cfg(test)]
    general(
        "1-hydrazinylideneethyl",
        "CC=NN",
        &[1],
        "P-65.1.7.2.2",
        "compound-substitutive",
    ),
    #[cfg(test)]
    pref(
        "N-hydroxybenzenecarboximidoyl",
        "c1ccccc1C=NO",
        &[6],
        "P-65.1.7.2.2",
        "n-hydroxy-systematic-imidoyl",
    ),
    #[cfg(test)]
    general(
        "N-hydroxybenzimidoyl",
        "c1ccccc1C=NO",
        &[6],
        "P-65.1.7.2.2",
        "retained-alternative",
    ),
    #[cfg(test)]
    general(
        "benzenecarbohydroximoyl",
        "c1ccccc1C=NO",
        &[6],
        "P-65.1.7.2.2",
        "former-hydroximoyl-alternative",
    ),
    // P-65.1.7.2.3, PDF p. 589.
    // P-65.1.7: shared typed functional-acyl operation; source assertion only.
    #[cfg(test)]
    pref(
        "ethaneselenoyl",
        "CC=[Se]",
        &[1],
        "P-65.1.7.2.3",
        "systematic-chalcogen-acyl",
    ),
    general(
        "selenoacetyl",
        "CC=[Se]",
        &[1],
        "P-65.1.7.2.3",
        "retained-alternative",
    ),
    general(
        "1-selanylideneethyl",
        "CC=[Se]",
        &[1],
        "P-65.1.7.2.3",
        "compound-substitutive",
    ),
    // P-65.1.7: shared typed functional-acyl operation; source assertion only.
    #[cfg(test)]
    pref(
        "methanethioyl",
        "C=S",
        &[0],
        "P-65.1.7.2.3",
        "systematic-chalcogen-acyl",
    ),
    general(
        "thioformyl",
        "C=S",
        &[0],
        "P-65.1.7.2.3",
        "retained-alternative",
    ),
    general(
        "sulfanylidenemethyl",
        "C=S",
        &[0],
        "P-65.1.7.2.3",
        "compound-substitutive",
    ),
    // P-65.1.7: shared typed functional-acyl operation; source assertion only.
    #[cfg(test)]
    pref(
        "benzenecarbothioyl",
        "c1ccccc1C=S",
        &[6],
        "P-65.1.7.2.3",
        "systematic-chalcogen-acyl",
    ),
    general(
        "thiobenzoyl",
        "c1ccccc1C=S",
        &[6],
        "P-65.1.7.2.3",
        "retained-alternative",
    ),
    // P-65.1.7: shared typed functional-acyl operation; source assertion only.
    #[cfg(test)]
    pref(
        "ethanebis(thioyl)",
        "S=CC=S",
        &[1, 2],
        "P-65.1.7.2.3",
        "systematic-chalcogen-diacyl",
    ),
    general(
        "dithiooxalyl",
        "S=CC=S",
        &[1, 2],
        "P-65.1.7.2.3",
        "retained-alternative",
    ),
    general(
        "bis(sulfanylidene)ethanediyl",
        "S=CC=S",
        &[1, 2],
        "P-65.1.7.2.3",
        "compound-substitutive",
    ),
    // P-65.1.7.2.4, PDF p. 589.
    #[cfg(test)]
    pref(
        "oxoacetyl",
        "O=CC=O",
        &[2],
        "P-65.1.7.2.4",
        "retained-oxoacetic-prefix",
    ),
    #[cfg(test)]
    pref(
        "chloro(oxo)acetyl",
        "ClC(=O)C=O",
        &[3],
        "P-65.1.7.2.4",
        "substituted-oxoacetyl",
    ),
    #[cfg(test)]
    general(
        "chlorooxalyl",
        "ClC(=O)C=O",
        &[3],
        "P-65.1.7.2.4",
        "traditional-alternative",
    ),
    pref(
        "carboxymethanethioyl",
        "O=C(O)C=S",
        &[3],
        "P-65.1.7.2.4",
        "carboxy-systematic-thioyl",
    ),
    pref(
        "hydroxy(sulfanylidene)acetyl",
        "OC(=S)C=O",
        &[3],
        "P-65.1.7.2.4",
        "simple-prefix-acetyl",
    ),
    pref(
        "hydroxy(sulfanylidene)ethanethioyl",
        "OC(=S)C=S",
        &[3],
        "P-65.1.7.2.4",
        "simple-prefix-thioyl",
    ),
    general(
        "hydroxybis(sulfanylidene)ethyl",
        "OC(=S)C=S",
        &[3],
        "P-65.1.7.2.4",
        "compound-substitutive",
    ),
    pref(
        "sulfanyl(sulfanylidene)ethanethioyl",
        "SC(=S)C=S",
        &[3],
        "P-65.1.7.2.4",
        "simple-prefix-thioyl",
    ),
    general(
        "trithiooxalo",
        "SC(=S)C=S",
        &[3],
        "P-65.1.7.2.4",
        "traditional-alternative",
    ),
    #[cfg(test)]
    pref(
        "oxalooxy",
        "O=C(O)C(=O)O",
        &[5],
        "P-65.1.7.2.4",
        "retained-oxalo-concatenation",
    ),
    #[cfg(test)]
    general(
        "(carboxycarbonyl)oxy",
        "O=C(O)C(=O)O",
        &[5],
        "P-65.1.7.2.4",
        "systematic-concatenation",
    ),
    #[cfg(test)]
    pref(
        "oxaloamino",
        "O=C(O)C(=O)N",
        &[5],
        "P-65.1.7.2.4",
        "retained-oxalo-concatenation",
    ),
    #[cfg(test)]
    general(
        "(carboxycarbonyl)amino",
        "O=C(O)C(=O)N",
        &[5],
        "P-65.1.7.2.4",
        "systematic-concatenation",
    ),
    pref(
        "oxalosulfanyl",
        "O=C(O)C(=O)S",
        &[5],
        "P-65.1.7.2.4",
        "retained-oxalo-concatenation",
    ),
    general(
        "(carboxycarbonyl)sulfanyl",
        "O=C(O)C(=O)S",
        &[5],
        "P-65.1.7.2.4",
        "systematic-concatenation",
    ),
    pref(
        "(carboxymethanethioyl)sulfanyl",
        "O=C(O)C(=S)S",
        &[5],
        "P-65.1.7.2.4",
        "systematic-concatenation",
    ),
    // P-65.1.7.3.1, PDF p. 590: traditional acyl names from acid names
    // retained only in general nomenclature remain general names. The
    // systematic substitutive forms are the preferred prefixes.
    #[cfg(test)]
    general(
        "1-oxobutyl",
        "CCCC=O",
        &[3],
        "P-65.1.7.3.1",
        "compound-substitutive",
    ),
    #[cfg(test)]
    general(
        "1-oxopropyl",
        "CCC=O",
        &[2],
        "P-65.1.7.3.1",
        "compound-substitutive",
    ),
    // P-65.1.7: migrated shared multiacyl role; retain source assertion only.
    #[cfg(test)]
    general(
        "malonyl",
        "O=CCC=O",
        &[1, 3],
        "P-65.1.7.3.1",
        "general-retained-acyl",
    ),
    // P-65.1.7: migrated shared multiacyl role; retain source assertion only.
    #[cfg(test)]
    pref(
        "propanedioyl",
        "O=CCC=O",
        &[1, 3],
        "P-65.1.7.3.1",
        "preferred-systematic-acyl",
    ),
    #[cfg(test)]
    general(
        "1,3-dioxopropane-1,3-diyl",
        "O=CCC=O",
        &[1, 3],
        "P-65.1.7.3.1",
        "compound-substitutive",
    ),
    // P-65.1.7: migrated shared multiacyl role; retain source assertion only.
    #[cfg(test)]
    general(
        "succinyl",
        "O=CCCC=O",
        &[1, 4],
        "P-65.1.7.3.1",
        "general-retained-acyl",
    ),
    // P-65.1.7: migrated shared multiacyl role; retain source assertion only.
    #[cfg(test)]
    pref(
        "butanedioyl",
        "O=CCCC=O",
        &[1, 4],
        "P-65.1.7.3.1",
        "preferred-systematic-acyl",
    ),
    #[cfg(test)]
    general(
        "1,4-dioxobutane-1,4-diyl",
        "O=CCCC=O",
        &[1, 4],
        "P-65.1.7.3.1",
        "compound-substitutive",
    ),
    // P-65.1.7: migrated shared multiacyl role; retain source assertion only.
    #[cfg(test)]
    general(
        "glutaryl",
        "O=CCCCC=O",
        &[1, 5],
        "P-65.1.7.3.1",
        "general-retained-acyl",
    ),
    // P-65.1.7: migrated shared multiacyl role; retain source assertion only.
    #[cfg(test)]
    pref(
        "pentanedioyl",
        "O=CCCCC=O",
        &[1, 5],
        "P-65.1.7.3.1",
        "preferred-systematic-acyl",
    ),
    #[cfg(test)]
    general(
        "1,5-dioxopentane-1,5-diyl",
        "O=CCCCC=O",
        &[1, 5],
        "P-65.1.7.3.1",
        "compound-substitutive",
    ),
    #[cfg(test)]
    general(
        "acryloyl",
        "C=CC=O",
        &[2],
        "P-65.1.7.3.1",
        "general-retained-acyl",
    ),
    #[cfg(test)]
    pref(
        "prop-2-enoyl",
        "C=CC=O",
        &[2],
        "P-65.1.7.3.1",
        "preferred-systematic-acyl",
    ),
    #[cfg(test)]
    general(
        "1-oxoprop-2-en-1-yl",
        "C=CC=O",
        &[2],
        "P-65.1.7.3.1",
        "compound-substitutive",
    ),
    #[cfg(test)]
    general(
        "methacryloyl",
        "C=C(C)C=O",
        &[3],
        "P-65.1.7.3.1",
        "general-retained-acyl",
    ),
    #[cfg(test)]
    pref(
        "2-methylprop-2-enoyl",
        "C=C(C)C=O",
        &[3],
        "P-65.1.7.3.1",
        "preferred-systematic-acyl",
    ),
    #[cfg(test)]
    general(
        "2-methyl-1-oxoprop-2-en-1-yl",
        "C=C(C)C=O",
        &[3],
        "P-65.1.7.3.1",
        "compound-substitutive",
    ),
    #[cfg(test)]
    general(
        "phthaloyl",
        "O=Cc1ccccc1C=O",
        &[1, 8],
        "P-65.1.7.3.1",
        "general-retained-acyl",
    ),
    #[cfg(test)]
    pref(
        "benzene-1,2-dicarbonyl",
        "O=Cc1ccccc1C=O",
        &[1, 8],
        "P-65.1.7.3.1",
        "preferred-systematic-acyl",
    ),
    #[cfg(test)]
    general(
        "1,2-phenylenebis(oxomethylene)",
        "O=Cc1ccccc1C=O",
        &[1, 8],
        "P-65.1.7.3.1",
        "compound-substitutive",
    ),
    // P-65.1.7.3.2, PDF pp. 590-591: retained general imidic and
    // hydrazonic acid names change `ic acid` to `oyl`; systematic forms are
    // preferred.
    #[cfg(test)]
    general(
        "propionimidoyl",
        "CCC=N",
        &[2],
        "P-65.1.7.3.2",
        "general-retained-imidoyl",
    ),
    // P-65.1.7: shared typed functional-acyl operation; source assertion only.
    #[cfg(test)]
    pref(
        "propanimidoyl",
        "CCC=N",
        &[2],
        "P-65.1.7.3.2",
        "preferred-systematic-imidoyl",
    ),
    #[cfg(test)]
    general(
        "1-iminopropyl",
        "CCC=N",
        &[2],
        "P-65.1.7.3.2",
        "compound-substitutive",
    ),
    #[cfg(test)]
    general(
        "acrylohydrazonoyl",
        "C=CC=NN",
        &[2],
        "P-65.1.7.3.2",
        "general-retained-hydrazonoyl",
    ),
    #[cfg(test)]
    pref(
        "prop-2-enehydrazonoyl",
        "C=CC=NN",
        &[2],
        "P-65.1.7.3.2",
        "preferred-systematic-hydrazonoyl",
    ),
    #[cfg(test)]
    general(
        "1-hydrazinylideneprop-2-en-1-yl",
        "C=CC=NN",
        &[2],
        "P-65.1.7.3.2",
        "compound-substitutive",
    ),
    #[cfg(test)]
    general(
        "succinimidoyl",
        "N=CCCC=N",
        &[1, 4],
        "P-65.1.7.3.2",
        "general-retained-imidoyl",
    ),
    // P-65.1.7: shared typed functional-acyl operation; source assertion only.
    #[cfg(test)]
    pref(
        "butanediimidoyl",
        "N=CCCC=N",
        &[1, 4],
        "P-65.1.7.3.2",
        "preferred-systematic-imidoyl",
    ),
    #[cfg(test)]
    general(
        "1,4-diiminobutane-1,4-diyl",
        "N=CCCC=N",
        &[1, 4],
        "P-65.1.7.3.2",
        "compound-substitutive",
    ),
    #[cfg(test)]
    general(
        "terephthalimidoyl",
        "N=Cc1ccc(C=N)cc1",
        &[1, 6],
        "P-65.1.7.3.2",
        "general-retained-imidoyl",
    ),
    #[cfg(test)]
    pref(
        "benzene-1,4-dicarboximidoyl",
        "N=Cc1ccc(C=N)cc1",
        &[1, 6],
        "P-65.1.7.3.2",
        "preferred-systematic-imidoyl",
    ),
    #[cfg(test)]
    general(
        "1,4-phenylenebis(iminomethylene)",
        "N=Cc1ccc(C=N)cc1",
        &[1, 6],
        "P-65.1.7.3.2",
        "compound-substitutive",
    ),
    // P-65.1.7.3.3, PDF p. 591: monocarboxylic retained-general names may
    // carry functional-replacement prefixes; dicarboxylic analogues instead
    // use the systematic P-65.1.7.4 construction.
    #[cfg(test)]
    general(
        "thiopropionyl",
        "CCC=S",
        &[2],
        "P-65.1.7.3.3",
        "general-functional-replacement",
    ),
    #[cfg(test)]
    pref(
        "propanethioyl",
        "CCC=S",
        &[2],
        "P-65.1.7.3.3",
        "preferred-systematic-thioyl",
    ),
    #[cfg(test)]
    general(
        "1-sulfanylidenepropyl",
        "CCC=S",
        &[2],
        "P-65.1.7.3.3",
        "compound-substitutive",
    ),
    #[cfg(test)]
    general(
        "selenoacryloyl",
        "C=CC=[Se]",
        &[2],
        "P-65.1.7.3.3",
        "general-functional-replacement",
    ),
    #[cfg(test)]
    pref(
        "prop-2-eneselenoyl",
        "C=CC=[Se]",
        &[2],
        "P-65.1.7.3.3",
        "preferred-systematic-selenoyl",
    ),
    #[cfg(test)]
    general(
        "1-selanylideneprop-2-en-1-yl",
        "C=CC=[Se]",
        &[2],
        "P-65.1.7.3.3",
        "compound-substitutive",
    ),
    general(
        "2-sulfanyl-1,2-bis(sulfanylidene)ethyl",
        "SC(=S)C=S",
        &[3],
        "P-65.1.7.3.3",
        "compound-substitutive",
    ),
    // P-65.1.7.4.1, PDF p. 591: remove each acid hydroxy and replace
    // `oic acid` with `oyl`; functional-replacement analogues also end in
    // `oyl`.
    // P-65.1.7: migrated shared multiacyl role; retain source assertion only.
    #[cfg(test)]
    pref(
        "decanedioyl",
        "O=CCCCCCCCCC=O",
        &[1, 10],
        "P-65.1.7.4.1",
        "oic-acid-to-oyl",
    ),
    #[cfg(test)]
    general(
        "1,10-dioxodecane-1,10-diyl",
        "O=CCCCCCCCCC=O",
        &[1, 10],
        "P-65.1.7.4.1",
        "compound-substitutive",
    ),
    #[cfg(test)]
    pref(
        "butanimidoyl",
        "CCCC=N",
        &[3],
        "P-65.1.7.4.1",
        "functional-replacement-oyl",
    ),
    #[cfg(test)]
    general(
        "butyrimidoyl",
        "CCCC=N",
        &[3],
        "P-65.1.7.4.1",
        "general-retained-imidoyl",
    ),
    #[cfg(test)]
    general(
        "1-iminobutyl",
        "CCCC=N",
        &[3],
        "P-65.1.7.4.1",
        "compound-substitutive",
    ),
    #[cfg(test)]
    pref(
        "propanediimidoyl",
        "N=CCC=N",
        &[1, 3],
        "P-65.1.7.4.1",
        "functional-replacement-oyl",
    ),
    #[cfg(test)]
    general(
        "malonimidoyl",
        "N=CCC=N",
        &[1, 3],
        "P-65.1.7.4.1",
        "general-retained-imidoyl",
    ),
    #[cfg(test)]
    general(
        "1,3-diiminopropane-1,3-diyl",
        "N=CCC=N",
        &[1, 3],
        "P-65.1.7.4.1",
        "compound-substitutive",
    ),
    general(
        "1-thioxopropyl",
        "CCC=S",
        &[2],
        "P-65.1.7.4.1",
        "compound-substitutive",
    ),
    // P-65.1.7: shared typed functional-acyl operation; source assertion only.
    #[cfg(test)]
    pref(
        "butanebis(thioyl)",
        "S=CCCC=S",
        &[1, 4],
        "P-65.1.7.4.1",
        "functional-replacement-oyl",
    ),
    general(
        "1,4-bis(sulfanylidene)butane-1,4-diyl",
        "S=CCCC=S",
        &[1, 4],
        "P-65.1.7.4.1",
        "compound-substitutive",
    ),
    general(
        "1,4-dithioxobutane-1,4-diyl",
        "S=CCCC=S",
        &[1, 4],
        "P-65.1.7.4.1",
        "compound-substitutive",
    ),
    // P-65.1.7.4.2, PDF p. 592: systematic suffix transformations for
    // acids named with carboxylic/carbochalcogenoic/carboximidic/
    // carbohydrazonic acid suffixes.
    #[cfg(test)]
    pref(
        "cyclohexanecarbonyl",
        "C1CCCCC1C=O",
        &[6],
        "P-65.1.7.4.2",
        "carboxylic-acid-to-carbonyl",
    ),
    #[cfg(test)]
    general(
        "cyclohexylcarbonyl",
        "C1CCCCC1C=O",
        &[6],
        "P-65.1.7.4.2",
        "compound-substitutive",
    ),
    #[cfg(test)]
    general(
        "cyclohexyl(oxo)methyl",
        "C1CCCCC1C=O",
        &[6],
        "P-65.1.7.4.2",
        "compound-substitutive",
    ),
    #[cfg(test)]
    pref(
        "cyclopentanecarboximidoyl",
        "C1CCCC1C=N",
        &[5],
        "P-65.1.7.4.2",
        "carboximidic-acid-to-carboximidoyl",
    ),
    #[cfg(test)]
    general(
        "cyclopentylcarbonimidoyl",
        "C1CCCC1C=N",
        &[5],
        "P-65.1.7.4.2",
        "compound-substitutive",
    ),
    #[cfg(test)]
    general(
        "cyclopentyl(imino)methyl",
        "C1CCCC1C=N",
        &[5],
        "P-65.1.7.4.2",
        "compound-substitutive",
    ),
    pref(
        "cyclohexane-1,2-dicarbothioyl",
        "C1(C=S)C(C=S)CCCC1",
        &[1, 4],
        "P-65.1.7.4.2",
        "carbothioic-acid-to-carbothioyl",
    ),
    #[cfg(test)]
    pref(
        "1-methylcyclopentane-1-carbohydrazonoyl",
        "C1(C)(C=NN)CCCC1",
        &[2],
        "P-65.1.7.4.2",
        "carbohydrazonic-acid-to-carbohydrazonoyl",
    ),
    #[cfg(test)]
    general(
        "hydrazinylidene(1-methylcyclopentyl)methyl",
        "C1(C)(C=NN)CCCC1",
        &[2],
        "P-65.1.7.4.2",
        "compound-substitutive",
    ),
    // P-65.1.7: migrated shared multiacyl role; retain source assertion only.
    #[cfg(test)]
    pref(
        "hexane-2,3,5-tricarbonyl",
        "CC(C=O)C(C=O)CC(C=O)C",
        &[2, 5, 9],
        "P-65.1.7.4.2",
        "carboxylic-acid-to-carbonyl",
    ),
    #[cfg(test)]
    general(
        "hexane-2,3,5-triyltris(oxomethylene)",
        "CC(C=O)C(C=O)CC(C=O)C",
        &[2, 5, 9],
        "P-65.1.7.4.2",
        "compound-substitutive",
    ),
    #[cfg(test)]
    general(
        "hexane-2,3,5-triyltris(carbonyl)",
        "CC(C=O)C(C=O)CC(C=O)C",
        &[2, 5, 9],
        "P-65.1.7.4.2",
        "compound-substitutive",
    ),
    // P-65.1.7: shared typed functional-acyl operation; source assertion only.
    #[cfg(test)]
    pref(
        "hexane-2,3,5-tricarbothioyl",
        "CC(C=S)C(C=S)CC(C=S)C",
        &[2, 5, 9],
        "P-65.1.7.4.2",
        "carbothioic-acid-to-carbothioyl",
    ),
    general(
        "hexane-2,3,5-triyltris(sulfanylidenemethylene)",
        "CC(C=S)C(C=S)CC(C=S)C",
        &[2, 5, 9],
        "P-65.1.7.4.2",
        "compound-substitutive",
    ),
    general(
        "hexane-2,3,5-triyltris(thioxomethylene)",
        "CC(C=S)C(C=S)CC(C=S)C",
        &[2, 5, 9],
        "P-65.1.7.4.2",
        "compound-substitutive",
    ),
    // P-65.1.7.4.3, PDF p. 592: chalcogen-replaced retained
    // dicarboxylic-acid acyl groups use systematic names, not retained
    // `dithio...yl` shortcuts.
    pref(
        "benzene-1,2-dicarbothioyl",
        "S=Cc1ccccc1C=S",
        &[1, 8],
        "P-65.1.7.4.3",
        "systematic-dicarbothioyl",
    ),
    general(
        "1,2-phenylenebis(sulfanylidenemethylene)",
        "S=Cc1ccccc1C=S",
        &[1, 8],
        "P-65.1.7.4.3",
        "compound-substitutive",
    ),
    general(
        "1,2-phenylenebis(thioxomethylene)",
        "S=Cc1ccccc1C=S",
        &[1, 8],
        "P-65.1.7.4.3",
        "compound-substitutive",
    ),
    // P-65.1.7.5, PDF pp. 592-593: unlike symmetrical diacyl names, mixed
    // terminal groups are expressed independently on an alkanediyl
    // substituent-group parent.
    // P-65.1.7: shared typed functional-acyl operation; source assertion only.
    #[cfg(test)]
    pref(
        "1-oxo-4-sulfanylidenebutane-1,4-diyl",
        "O=CCCC=S",
        &[1, 4],
        "P-65.1.7.5",
        "mixed-acyl-alkanediyl",
    ),
    // P-65.1.7: shared typed functional-acyl operation; source assertion only.
    #[cfg(test)]
    pref(
        "1-imino-2-selanylideneethane-1,2-diyl",
        "N=CC=[Se]",
        &[1, 2],
        "P-65.1.7.5",
        "mixed-acyl-alkanediyl",
    ),
];

const REJECTED_NAMES: &[&str] = &[
    "carboxyformyl",
    "hydroxy(oxo)acetyl",
    "2-thiooxalo",
    "2-hydroxy-2-thiooxalyl",
    "1,2-dithiooxalyl",
    // P-65.1.7.4.1 and P-65.1.7.4.3 explicitly displace these retained
    // shortcuts after functional replacement.
    "dithiosuccinyl",
    "dithiophthaloyl",
];

const fn pref(
    name: &'static str,
    hydrogenated_smiles: &'static str,
    attachments: &'static [usize],
    section: &'static str,
    method: &'static str,
) -> SourcePrefix {
    source(
        name,
        hydrogenated_smiles,
        attachments,
        NameKind::Preferred,
        section,
        method,
    )
}

const fn general(
    name: &'static str,
    hydrogenated_smiles: &'static str,
    attachments: &'static [usize],
    section: &'static str,
    method: &'static str,
) -> SourcePrefix {
    source(
        name,
        hydrogenated_smiles,
        attachments,
        NameKind::Systematic,
        section,
        method,
    )
}

const fn source(
    name: &'static str,
    hydrogenated_smiles: &'static str,
    attachments: &'static [usize],
    kind: NameKind,
    section: &'static str,
    method: &'static str,
) -> SourcePrefix {
    SourcePrefix {
        name,
        hydrogenated_smiles,
        attachments,
        kind,
        section,
        method,
    }
}

pub(crate) fn p65_1_7_rejected_source_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

pub(crate) fn name_p65_1_7_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_source(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_1_7_source_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_source(graph, NameKind::Systematic)
}

fn name_source(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    // P-65.1.7/P-71.3.1: migrated actual carboacyl graphs use the shared
    // mapped operation even when an unmigrated compound alias supplied them.
    // An owned failure cannot fall back to a whole source answer.
    if let Some(plan) = super::acyl_role::plan_acyl_role(graph, true)? {
        return plan.render(kind);
    }
    for source in SOURCE_PREFIXES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is outside the directly reviewed P-65.1.7.2-.5 source set",
    ))
}

pub(crate) fn parse_p65_1_7_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<P6517SourceParse, NamingFailure> {
    if p65_1_7_rejected_source_name(name) {
        return Err(invalid(format!(
            "{name} is explicitly displaced by P-65.1.7"
        )));
    }
    let source = SOURCE_PREFIXES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| {
            unsupported("name is outside the directly reviewed P-65.1.7.2-.5 source set")
        })?;
    if let Some(kind) = requested_kind
        && kind != source.kind
    {
        return Err(invalid(format!(
            "{} is {:?}, not {kind:?}",
            source.name, source.kind
        )));
    }
    let graph = source_graph(source)?;
    let named = name_source(&graph, source.kind)?;
    Ok(P6517SourceParse {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: named.kind,
    })
}

fn source_graph(source: &SourcePrefix) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = crate::smiles::parse_smiles(source.hydrogenated_smiles).map_err(invalid)?;
    let mut sites = Vec::with_capacity(source.attachments.len());
    for &index in source.attachments {
        let atom = graph.atoms.get_mut(index).ok_or_else(|| {
            invalid(format!(
                "{} attachment index {index} is absent",
                source.name
            ))
        })?;
        if atom.implicit_hydrogens == 0 {
            return Err(invalid(format!(
                "{} hydrogenated source has no removable hydrogen at atom {index}",
                source.name
            )));
        }
        atom.implicit_hydrogens -= 1;
        atom.radical = RadicalState::Doublet;
        sites.push(FreeValenceSiteV1 {
            atom: atom.id.clone(),
            order: FreeValenceOrderV1::Single,
        });
    }
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 { sites })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn result(source: &SourcePrefix) -> NamingResult {
    let mut decisions = vec![RuleDecision {
        rule_id: format!("en.iupac2013.p65.1.7.2.{}", source.method),
        source_section: source.section.into(),
        summary: "removed the source acid hydroxy group and preserved the resulting typed free valence in the acyl prefix"
            .into(),
    }];
    if matches!(
        source.name,
        "methanethioyl" | "methaneselenoyl" | "methanetelluroyl"
    ) {
        // P-66.6.3/Table 6.4 independently selects the same external-carbon
        // aldehyde-chalcogen prefixes. Preserve that later rule authority
        // when the earlier P-65 acyl-prefix route wins public dispatch.
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p66.6.3.table-6.4.external-carbon-prefix".into(),
            source_section: "P-66.6.3/Table 6.4".into(),
            summary: "recognized the acyl fragment as the preferred external-carbon prefix for a chalcogen analogue of an aldehyde".into(),
        });
    }
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    }
}

fn invalid(message: impl ToString) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.to_string(),
    }
}

fn unsupported(message: impl ToString) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: message.to_string(),
        rule_area: "P-65.1.7.2-.5 source-reviewed acyl groups".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_p65_1_7_2_to_5_prefix_has_a_public_typed_free_valence_route() {
        let engine = EnglishIupac2013Engine;
        // Exercise every independent source even when another family
        // fails. A matching free-valence count alone does not establish
        // that the open carbon, ligand, charge and bonds agree.
        let mut failures = Vec::new();
        for source in SOURCE_PREFIXES {
            let check = || -> Result<(), String> {
                let parsed = engine.parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(source.kind),
                }).map_err(|e| format!("parse: {e:?}"))?;
                let expected = source_graph(source).map_err(|e| format!("target: {e:?}"))?;
                let free = parsed.graph.free_valence_topology()?;
                if free.sites.len() != source.attachments.len() ||
                    !parsed.graph.is_isomorphic_to(&expected)? {
                    return Err("source graph or attachment mismatch".into());
                }
                let named = engine.name_graph(&parsed.graph, &NamingOptions {
                    language: NamingLanguage::English, kind: source.kind,
                }).map_err(|e| format!("name: {e:?}"))?;
                if named.name != parsed.canonical_name {
                    return Err(format!("{} vs {}", named.name, parsed.canonical_name));
                }
                if !named.decisions.iter().any(|d| d.source_section.starts_with("P-65.1.7")) {
                    return Err("missing P-65.1.7 evidence".into());
                }
                Ok(())
            };
            if let Err(e) = check() {
                failures.push(format!("{}: {e}", source.name));
            }
        }
        assert!(failures.is_empty(), "{}", failures.join("\n"));
    }
}
