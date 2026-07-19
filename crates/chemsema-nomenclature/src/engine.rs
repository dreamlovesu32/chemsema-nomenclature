use crate::english::{name_haloform_retained, name_organic};
use crate::smiles::parse_smiles;
use crate::{NamingFailure, NamingLanguage, NamingResult, NomenclatureEngine, SmilesNamingRequest};

#[derive(Debug, Default, Clone, Copy)]
pub struct EnglishIupac2013Engine;

impl NomenclatureEngine for EnglishIupac2013Engine {
    fn name_smiles(&self, request: &SmilesNamingRequest) -> Result<NamingResult, NamingFailure> {
        if request.language != NamingLanguage::English {
            return Err(NamingFailure::Unsupported {
                feature: "Chinese naming through the English IUPAC 2013 engine".into(),
                rule_area: "CCS 2017 independent implementation track".into(),
            });
        }
        let graph = parse_smiles(&request.smiles)
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        let result = if request.kind == crate::NameKind::Retained
            && graph
                .atoms
                .iter()
                .all(|atom| matches!(atom.atomic_number, 6 | 17 | 35 | 53))
        {
            name_haloform_retained(&graph)?
        } else {
            name_organic(&graph)?
        };
        if result.kind != request.kind {
            return Err(NamingFailure::Unsupported {
                feature: format!(
                    "requested {:?} name but current rule selected {:?}",
                    request.kind, result.kind
                ),
                rule_area: "preferred, systematic, retained, and common name classification".into(),
            });
        }
        Ok(result)
    }
}
