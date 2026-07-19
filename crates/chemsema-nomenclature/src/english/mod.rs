mod alkane;
mod cyclic;
mod functional;
pub mod fundamentals;
mod halogen;
pub mod orthography;
mod parser;

pub use alkane::name_alkane;
pub use cyclic::name_hydrocarbon;
pub use functional::{
    EnglishOxygenNameParseResult, OxygenFunctionClass, name_organic, name_oxygen_compound,
    parse_oxygen_name,
};
pub use halogen::{
    EnglishHalogenNameParseResult, name_haloform_retained, name_halogen_compound,
    parse_halogen_name,
};
pub use parser::{
    BondLocantAst, EnglishHydrocarbonNameAst, EnglishHydrocarbonParentAst,
    EnglishHydrocarbonParseResult, SimpleAlkylSubstituentAst, parse_hydrocarbon_ast,
    parse_hydrocarbon_name,
};
