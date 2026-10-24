//! Private process context; graph annotations cannot request an incomplete name.
use super::isotope::P8_BASE_SELECTION_ASSUMPTION;
use super::stereo::P9_BASE_SELECTION_ASSUMPTION;
use crate::graph::ChemicalGraphV1;

// P-12.4/graph contract 3.5: output purpose is process context, never a
// user-supplied graph annotation. This private bridge retains legacy internal
// selection flags until the remaining family validators migrate to typed context.
#[derive(Clone, Copy)]
pub(super) enum NamingPurpose {
    Complete,
    IsotopicBase,
    StereochemicalBase,
}

impl NamingPurpose {
    // P-12.4: only private recursive family code may recover this bridge.
    // Public family entry points prepare Complete mode before reaching it.
    pub(super) fn from_internal_graph(graph: &ChemicalGraphV1) -> Self {
        if graph
            .assumptions
            .iter()
            .any(|a| a.code == P8_BASE_SELECTION_ASSUMPTION)
        {
            Self::IsotopicBase
        } else if graph
            .assumptions
            .iter()
            .any(|a| a.code == P9_BASE_SELECTION_ASSUMPTION)
        {
            Self::StereochemicalBase
        } else {
            Self::Complete
        }
    }

    pub(super) fn prepare<'a>(
        self,
        graph: &'a ChemicalGraphV1,
    ) -> Result<std::borrow::Cow<'a, ChemicalGraphV1>, crate::NamingFailure> {
        crate::engine::validate_public_graph_semantics(graph)?;
        let control = |code: &str| {
            matches!(
                code,
                P8_BASE_SELECTION_ASSUMPTION | P9_BASE_SELECTION_ASSUMPTION
            )
        };
        if matches!(self, Self::Complete) && !graph.assumptions.iter().any(|a| control(&a.code)) {
            return Ok(std::borrow::Cow::Borrowed(graph));
        }
        let mut prepared = graph.clone();
        prepared.assumptions.retain(|a| !control(&a.code));
        let code = match self {
            Self::Complete => None,
            Self::IsotopicBase => Some(P8_BASE_SELECTION_ASSUMPTION),
            Self::StereochemicalBase => Some(P9_BASE_SELECTION_ASSUMPTION),
        };
        if let Some(code) = code {
            prepared.assumptions.push(crate::graph::GraphAssumptionV1 {
                code: code.into(),
                detail: Some("private typed parent-selection purpose".into()),
            });
        }
        Ok(std::borrow::Cow::Owned(prepared))
    }
}
