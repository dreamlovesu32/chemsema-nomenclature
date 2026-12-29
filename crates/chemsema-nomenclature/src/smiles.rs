use std::collections::{BTreeMap, HashMap, HashSet};

use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    DoubleBondRelationV1, GraphAssumptionV1, RadicalState, StereoElementV1, StereoReferenceV1,
    TetrahedralParityV1,
};

#[derive(Debug, Clone)]
struct ParsedAtom {
    atomic_number: u8,
    isotope: Option<u16>,
    formal_charge: i16,
    explicit_hydrogens: Option<u8>,
    aromatic: bool,
    chiral: Option<TetrahedralParityV1>,
    bracketed: bool,
}

#[derive(Debug, Clone)]
struct ParsedBond {
    left: usize,
    right: usize,
    kind: BondKind,
    dative_direction: Option<(usize, usize)>,
    direction: Option<BondDirection>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BondDirection {
    Slash,
    Backslash,
}

#[derive(Debug, Clone, Copy)]
struct PendingBond {
    kind: BondKind,
    dative_reversed: bool,
    direction: Option<BondDirection>,
    explicit: bool,
}

impl Default for PendingBond {
    fn default() -> Self {
        Self {
            kind: BondKind::Single,
            dative_reversed: false,
            direction: None,
            explicit: false,
        }
    }
}

/// Parse practical SMILES into the nomenclature project's stable `ChemicalGraphV1`.
///
/// This parser is intentionally owned by `chemsema-nomenclature`: it does not depend on the
/// ChemSema drawing/chemistry core. It accepts ordinary organic-subset atoms, bracket atoms for the
/// periodic table, branches, ring closures, multi-component dot syntax, isotopes, charges, explicit
/// hydrogens, aromatic lower-case atoms, dative arrows, and the SMILES `@`/`@@`, `/`/`\`
/// stereochemical annotations that can be represented in GraphV1.
pub fn parse_smiles(input: &str) -> Result<ChemicalGraphV1, String> {
    parse_adapter_smiles(input)
}

/// Backward-compatible name for the in-crate parser. The implementation is no longer a tiny
/// aliphatic adapter; callers keep receiving a validated `ChemicalGraphV1`.
pub fn parse_adapter_smiles(input: &str) -> Result<ChemicalGraphV1, String> {
    SmilesParser::new(input).parse().map_err(AdapterFailure::message)
}

// SMILES adapter boundary: syntax/invalid valence and unavailable electronic
// semantics stay distinct at the public naming API; legacy parser keeps String.
pub(crate) fn parse_smiles_for_naming(input:&str)->Result<ChemicalGraphV1,crate::NamingFailure> {
    SmilesParser::new(input).parse().map_err(|error|match error {
        AdapterFailure::Invalid(message)=>crate::NamingFailure::InvalidInput {message},
        AdapterFailure::Unsupported(feature)=>crate::NamingFailure::Unsupported {feature,rule_area:"SMILES explicit-valence electronic-state adapter / ChemicalGraphV1".into()},
    })
}
#[derive(Debug)]
enum AdapterFailure {Invalid(String),Unsupported(String)}
impl From<String> for AdapterFailure {fn from(message:String)->Self {Self::Invalid(message)}}
impl From<&str> for AdapterFailure {fn from(message:&str)->Self {Self::Invalid(message.into())}}
impl AdapterFailure {
    fn message(self)->String {match self {Self::Invalid(s)=>s,Self::Unsupported(s)=>format!("unsupported SMILES electronic state: {s}")}}
}

struct SmilesParser<'a> {
    input: &'a str,
    chars: Vec<char>,
    cursor: usize,
    atoms: Vec<ParsedAtom>,
    bonds: Vec<ParsedBond>,
    current: Option<usize>,
    branches: Vec<usize>,
    rings: HashMap<usize, (usize, PendingBond, usize)>,
    pending: PendingBond,
    chiral_ligands: Vec<Vec<Option<StereoReferenceV1>>>,
    component_starts: Vec<usize>,
    assumptions: Vec<GraphAssumptionV1>,
}

impl<'a> SmilesParser<'a> {
    fn new(input: &'a str) -> Self {
        Self {
            input,
            chars: input.chars().collect(),
            cursor: 0,
            atoms: Vec::new(),
            bonds: Vec::new(),
            current: None,
            branches: Vec::new(),
            rings: HashMap::new(),
            pending: PendingBond::default(),
            chiral_ligands: Vec::new(),
            component_starts: Vec::new(),
            assumptions: vec![GraphAssumptionV1 {
                code: "chemsema-nomenclature-smiles-parser".into(),
                detail: Some(
                    "SMILES was parsed by the independent nomenclature crate parser".into(),
                ),
            }],
        }
    }

    fn parse(mut self) -> Result<ChemicalGraphV1, AdapterFailure> {
        if self.input.is_empty() {
            return Err("SMILES is empty".into());
        }
        while self.cursor < self.chars.len() {
            match self.chars[self.cursor] {
                '[' => self.parse_bracket_atom()?,
                '(' => {
                    self.branches
                        .push(self.current.ok_or("branch starts before an atom")?);
                    self.cursor += 1;
                }
                ')' => {
                    self.current =
                        Some(self.branches.pop().ok_or("unmatched closing parenthesis")?);
                    self.pending = PendingBond::default();
                    self.cursor += 1;
                }
                '.' => {
                    if self.current.is_none() || self.pending.explicit {
                        return Err("dot component separator is not between atom tokens".into());
                    }
                    self.current = None;
                    self.pending = PendingBond::default();
                    self.cursor += 1;
                }
                '0'..='9' | '%' => self.parse_ring()?,
                '-' | '=' | '#' | '$' | ':' | '/' | '\\' => self.parse_bond()?,
                '<' | '>' => self.parse_dative_bond()?,
                '*' => self.parse_organic_atom()?,
                'A'..='Z' | 'a'..='z' => self.parse_organic_atom()?,
                other => return Err(format!("unsupported SMILES token: {other}").into()),
            }
        }
        if !self.branches.is_empty() {
            return Err("unclosed branch parenthesis".into());
        }
        if !self.rings.is_empty() {
            return Err("unclosed ring label".into());
        }
        if self.pending.explicit {
            return Err("SMILES ends with a bond symbol".into());
        }
        self.finish_graph()
    }

    fn parse_organic_atom(&mut self) -> Result<(), String> {
        let start = self.cursor;
        let first = self.chars[self.cursor];
        let (symbol, consumed, aromatic) = if first == '*' {
            ("*".to_owned(), 1, false)
        } else if first.is_ascii_lowercase() {
            let two = self
                .chars
                .get(self.cursor..self.cursor + 2)
                .map(|value| value.iter().collect::<String>())
                .unwrap_or_default();
            if matches!(two.as_str(), "se" | "as") {
                (canonical_symbol(&two), 2, true)
            } else if matches!(first, 'b' | 'c' | 'n' | 'o' | 'p' | 's') {
                (canonical_symbol(&first.to_string()), 1, true)
            } else {
                return Err(format!("unsupported aromatic atom '{}'", first));
            }
        } else {
            let two = self
                .chars
                .get(self.cursor..self.cursor + 2)
                .map(|value| value.iter().collect::<String>())
                .unwrap_or_default();
            if matches!(
                two.as_str(),
                "Cl" | "Br"
                    | "Si"
                    | "As"
                    | "Se"
                    | "Te"
                    | "Na"
                    | "Li"
                    | "Al"
                    | "Ca"
                    | "Fe"
                    | "Mg"
                    | "Zn"
                    | "Cu"
                    | "Ag"
                    | "Sn"
                    | "Pb"
                    | "Hg"
                    | "Pt"
                    | "Au"
            ) {
                (two, 2, false)
            } else if matches!(first, 'B' | 'C' | 'N' | 'O' | 'P' | 'S' | 'F' | 'I') {
                (first.to_string(), 1, false)
            } else {
                return Err(format!("unsupported organic-subset atom '{}'", first));
            }
        };
        let atomic_number = atomic_number(&symbol).ok_or_else(|| {
            format!(
                "unknown element symbol '{symbol}' at character {}",
                start + 1
            )
        })?;
        self.cursor += consumed;
        self.add_atom(ParsedAtom {
            atomic_number,
            isotope: None,
            formal_charge: 0,
            explicit_hydrogens: None,
            aromatic,
            chiral: None,
            bracketed: false,
        })
    }

    fn parse_bracket_atom(&mut self) -> Result<(), String> {
        let start = self.cursor;
        self.cursor += 1;
        let mut isotope = String::new();
        while self.peek().is_some_and(|value| value.is_ascii_digit()) {
            isotope.push(self.bump().unwrap());
        }
        let isotope = if isotope.is_empty() {
            None
        } else {
            Some(
                isotope
                    .parse::<u16>()
                    .map_err(|_| "isotope mass number is outside u16".to_owned())?,
            )
        };

        let symbol_text = self.parse_bracket_symbol()?;
        let aromatic = symbol_text
            .chars()
            .next()
            .is_some_and(|value| value.is_ascii_lowercase());
        let symbol = canonical_symbol(&symbol_text);
        let atomic_number = atomic_number(&symbol)
            .ok_or_else(|| format!("unknown bracket atom symbol '{symbol_text}'"))?;

        let mut chiral = None;
        let mut explicit_hydrogens = None;
        let mut formal_charge = 0i16;
        let mut saw_atom_map = false;
        while let Some(value) = self.peek() {
            match value {
                '@' => {
                    if chiral.is_some() {
                        return Err("repeated tetrahedral specification".into());
                    }
                    self.cursor += 1;
                    if self.peek() == Some('@') {
                        self.cursor += 1;
                        chiral = Some(TetrahedralParityV1::Clockwise);
                    } else {
                        chiral = Some(TetrahedralParityV1::Anticlockwise);
                    }
                }
                'H' => {
                    self.cursor += 1;
                    let count = if self.peek().is_some_and(|next| next.is_ascii_digit()) {
                        self.bump().unwrap().to_digit(10).unwrap() as u8
                    } else {
                        1
                    };
                    explicit_hydrogens = Some(count);
                }
                '+' | '-' => {
                    formal_charge += self.parse_charge()?;
                }
                ':' => {
                    saw_atom_map = true;
                    self.cursor += 1;
                    if !self.peek().is_some_and(|next| next.is_ascii_digit()) {
                        return Err("atom map ':' must be followed by digits".into());
                    }
                    while self.peek().is_some_and(|next| next.is_ascii_digit()) {
                        self.cursor += 1;
                    }
                }
                ']' => {
                    self.cursor += 1;
                    if saw_atom_map {
                        self.assumptions.push(GraphAssumptionV1 {
                            code: "smiles-atom-map-ignored".into(),
                            detail: Some(
                                "SMILES atom-map class was parsed for syntax but is not structural in GraphV1"
                                    .into(),
                            ),
                        });
                    }
                    return self.add_atom(ParsedAtom {
                        atomic_number,
                        isotope,
                        formal_charge,
                        explicit_hydrogens,
                        aromatic,
                        chiral,
                        bracketed: true,
                    });
                }
                other => {
                    return Err(format!(
                        "unsupported bracket atom suffix '{}' at character {}",
                        other,
                        self.cursor + 1
                    ));
                }
            }
        }
        Err(format!(
            "unclosed bracket atom starting at character {}",
            start + 1
        ))
    }

    fn parse_bracket_symbol(&mut self) -> Result<String, String> {
        let first = self
            .bump()
            .ok_or("bracket atom is missing an element symbol")?;
        if first == '*' {
            return Ok("*".into());
        }
        if !first.is_ascii_alphabetic() {
            return Err("bracket atom is missing an element symbol".into());
        }
        let mut symbol = first.to_string();
        if self.peek().is_some_and(|value| value.is_ascii_lowercase()) {
            let two = format!("{}{}", first, self.peek().unwrap());
            if atomic_number(&canonical_symbol(&two)).is_some() {
                symbol.push(self.bump().unwrap());
            }
        }
        Ok(symbol)
    }

    fn parse_charge(&mut self) -> Result<i16, String> {
        let sign = self.bump().unwrap();
        let multiplier = if sign == '+' { 1 } else { -1 };
        if self.peek() == Some(sign) {
            let mut count = 1i16;
            while self.peek() == Some(sign) {
                self.cursor += 1;
                count += 1;
            }
            Ok(multiplier * count)
        } else {
            let mut digits = String::new();
            while self.peek().is_some_and(|next| next.is_ascii_digit()) {
                digits.push(self.bump().unwrap());
            }
            if digits.is_empty() {
                Ok(multiplier)
            } else {
                Ok(multiplier
                    * digits
                        .parse::<i16>()
                        .map_err(|_| "formal charge is outside i16".to_owned())?)
            }
        }
    }

    fn parse_bond(&mut self) -> Result<(), String> {
        if self.current.is_none() || self.pending.explicit {
            return Err("bond symbol is not between two atom or ring tokens".into());
        }
        let value = self.bump().unwrap();
        self.pending = match value {
            '-' if self.peek() == Some('>') => {
                self.cursor += 1;
                PendingBond {
                    kind: BondKind::Dative,
                    dative_reversed: false,
                    explicit: true,
                    ..PendingBond::default()
                }
            }
            '-' => PendingBond {
                kind: BondKind::Single,
                explicit: true,
                ..PendingBond::default()
            },
            '=' => PendingBond {
                kind: BondKind::Double,
                explicit: true,
                ..PendingBond::default()
            },
            '#' => PendingBond {
                kind: BondKind::Triple,
                explicit: true,
                ..PendingBond::default()
            },
            '$' => PendingBond {
                kind: BondKind::Quadruple,
                explicit: true,
                ..PendingBond::default()
            },
            ':' => PendingBond {
                kind: BondKind::Aromatic,
                explicit: true,
                ..PendingBond::default()
            },
            '/' => PendingBond {
                kind: BondKind::Single,
                direction: Some(BondDirection::Slash),
                explicit: true,
                ..PendingBond::default()
            },
            '\\' => PendingBond {
                kind: BondKind::Single,
                direction: Some(BondDirection::Backslash),
                explicit: true,
                ..PendingBond::default()
            },
            _ => unreachable!(),
        };
        Ok(())
    }

    fn parse_dative_bond(&mut self) -> Result<(), String> {
        if self.current.is_none() || self.pending.explicit {
            return Err("dative bond is not between two atom or ring tokens".into());
        }
        match (self.chars.get(self.cursor), self.chars.get(self.cursor + 1)) {
            (Some('>'), Some('-')) => {
                self.cursor += 2;
                self.pending = PendingBond {
                    kind: BondKind::Dative,
                    dative_reversed: false,
                    explicit: true,
                    ..PendingBond::default()
                };
                Ok(())
            }
            (Some('<'), Some('-')) => {
                self.cursor += 2;
                self.pending = PendingBond {
                    kind: BondKind::Dative,
                    dative_reversed: true,
                    explicit: true,
                    ..PendingBond::default()
                };
                Ok(())
            }
            _ => Err("dative bond must be written as '->' or '<-'".into()),
        }
    }

    fn parse_ring(&mut self) -> Result<(), String> {
        let node = self.current.ok_or("ring closure occurs before an atom")?;
        let (label, consumed) = parse_ring_label(&self.chars[self.cursor..])?;
        self.cursor += consumed;
        if let Some((other, opening, slot)) = self.rings.remove(&label) {
            let pending = if self.pending.explicit {
                self.pending
            } else {
                opening
            };
            self.add_bond(other, node, pending)?;
            // Daylight 3.3.3: a ring digit occupies its lexical slot.
            // Closing a later branch must not reorder this ligand.
            let ligand = self.chiral_ligands[other].pop().unwrap();
            self.chiral_ligands[other][slot] = ligand;
        } else {
            let slot = self.chiral_ligands[node].len();
            self.chiral_ligands[node].push(None);
            self.rings.insert(label, (node, self.pending, slot));
        }
        self.pending = PendingBond::default();
        Ok(())
    }

    fn add_atom(&mut self, atom: ParsedAtom) -> Result<(), String> {
        let index = self.atoms.len();
        self.atoms.push(atom);
        self.chiral_ligands.push(Vec::new());
        if let Some(previous) = self.current {
            self.add_bond(previous, index, self.pending)?;
        } else {
            self.component_starts.push(index);
        }
        self.current = Some(index);
        self.pending = PendingBond::default();
        Ok(())
    }

    fn add_bond(&mut self, left: usize, right: usize, pending: PendingBond) -> Result<(), String> {
        if left == right
            || self.bonds.iter().any(|bond| {
                (bond.left == left && bond.right == right)
                    || (bond.left == right && bond.right == left)
            })
        {
            return Err("bond creates a self-loop or duplicate edge".into());
        }
        let kind = if pending.explicit {
            pending.kind
        } else if self.atoms[left].aromatic && self.atoms[right].aromatic {
            BondKind::Aromatic
        } else {
            BondKind::Single
        };
        let dative_direction = (kind == BondKind::Dative).then(|| {
            if pending.dative_reversed {
                (right, left)
            } else {
                (left, right)
            }
        });
        self.bonds.push(ParsedBond {
            left,
            right,
            kind,
            dative_direction,
            direction: pending.direction,
        });
        self.chiral_ligands[left].push(Some(StereoReferenceV1::Atom(atom_id(right))));
        self.chiral_ligands[right].push(Some(StereoReferenceV1::Atom(atom_id(left))));
        Ok(())
    }

    fn finish_graph(mut self) -> Result<ChemicalGraphV1, AdapterFailure> {
        if self.atoms.is_empty() {
            return Err("SMILES has no atoms".into());
        }
        let hydrogens = self.hydrogen_counts()?;
        let radicals=self.electronic_states(&hydrogens)?;
        if hydrogens.iter().enumerate().any(|(index, hydrogen_count)| {
            *hydrogen_count == 0
                && self.atoms[index].explicit_hydrogens.is_none()
                && default_valence(
                    self.atoms[index].atomic_number,
                    self.atoms[index].aromatic,
                    self.atoms[index].formal_charge,
                )
                .is_some_and(|default| self.bond_order_sum(index) > default)
        }) {
            self.assumptions.push(GraphAssumptionV1 {
                code: "smiles-valence-exceeds-default-no-implicit-hydrogen".into(),
                detail: Some(
                    "RDKit-style SMILES valence exceeds the parser's default implicit-hydrogen table; GraphV1 stores zero implicit hydrogens instead of rejecting the structure"
                        .into(),
                ),
            });
        }
        if radicals.iter().any(|state|*state==RadicalState::Doublet) {
            self.assumptions.push(GraphAssumptionV1 {code:"smiles-explicit-valence-single-electron-state".into(),detail:Some("Bracket H/charge and completed bond valence determine a single-electron radical under the declared practical main-group adapter; no molecular spin coupling is inferred".into())});
        }
        let atoms = self
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| AtomV1 {
                id: atom_id(index),
                atomic_number: atom.atomic_number,
                isotope: atom.isotope,
                formal_charge: atom.formal_charge,
                radical: radicals[index].clone(),
                implicit_hydrogens: hydrogens[index],
            })
            .collect::<Vec<_>>();
        let bonds = self
            .bonds
            .iter()
            .enumerate()
            .map(|(index, bond)| BondV1 {
                id: bond_id(index),
                atoms: [atom_id(bond.left), atom_id(bond.right)],
                kind: bond.kind,
                dative_direction: bond
                    .dative_direction
                    .map(|(from, to)| format!("{}->{}", atom_id(from), atom_id(to))),
            })
            .collect::<Vec<_>>();
        // A tetrahedron cannot be inferred from a partial tuple. In
        // particular do not truncate a fifth ligand or drop a specified
        // stereocenter with an unrepresented lone-pair reference.
        for (i, atom) in self.atoms.iter().enumerate() {
            if atom.chiral.is_some()
                && (hydrogens[i] > 1 || self.chiral_ligands[i].len() + usize::from(hydrogens[i]) != 4)
            {
                return Err(AdapterFailure::Unsupported(
                    "tetrahedral SMILES requires four mapped ligands including at most one virtual hydrogen".into(),
                ));
            }
        }
        let stereo = self.stereo_elements(&hydrogens);
        if self.atoms.iter().any(|atom| atom.aromatic)
            || self
                .bonds
                .iter()
                .any(|bond| bond.kind == BondKind::Aromatic)
        {
            self.assumptions.push(GraphAssumptionV1 {
                code: "smiles-aromatic-bonds-preserved".into(),
                detail: Some(
                    "Aromatic SMILES atoms/bonds are represented as GraphV1 aromatic bonds".into(),
                ),
            });
        }
        if self
            .atoms
            .iter()
            .any(|atom| atom.explicit_hydrogens.is_some())
        {
            self.assumptions.push(GraphAssumptionV1 {
                code: "explicit-smiles-hydrogens-folded-into-hydrogen-count".into(),
                detail: Some(
                    "Bracket explicit hydrogens from SMILES are represented in GraphV1's hydrogen count"
                        .into(),
                ),
            });
        }
        let graph = ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            atoms,
            bonds,
            stereo,
            components: components_for(self.atoms.len(), &self.bonds),
            assumptions: self.assumptions,
        };
        graph.validate()?;
        Ok(graph)
    }

    // OpenSMILES3.1.2/3.1.5; practical adapter electron convention
    // reviewed against RDKit Release_2026_03_4 MolOps::assignRadicals.
    // Decide only after all connections/closures, never from an atom token alone.
    fn electronic_states(&self,hydrogens:&[u8])->Result<Vec<RadicalState>,AdapterFailure> {
        self.atoms.iter().enumerate().map(|(index,atom)| {
            if !atom.bracketed{return Ok(RadicalState::None);}
            // Frozen assignRadicals metal boundary: isolated s-block atoms
            // have known ns occupancy; never use odd/even electron counting
            // to assign the total spin of a transition-metal complex.
            let s_electrons=match atom.atomic_number {3|11|19|37|55|87=>Some(1),4|12|20|38|56|88=>Some(2),_=>None};
            if let Some(outer)=s_electrons {
                if hydrogens[index]==0&&!self.bonds.iter().any(|b|b.left==index||b.right==index) {
                    return match outer-i32::from(atom.formal_charge) {
                        0|2=>Ok(RadicalState::None),1=>Ok(RadicalState::Doublet),
                        _=>Err(AdapterFailure::Unsupported(format!("isolated s-block atom {} needs an explicit electronic state for this charge",index+1))),
                    };
                }
            }
            let Some(outer)=main_group_outer_electrons(atom.atomic_number)else{return Ok(RadicalState::None);};
            // OpenSMILES3.1.5 explicitly permits neutral N valence3/5;
            // P-62.5 also uses formal lambda5-N oxo representations. Do not
            // import RDKit sanitization's N3-only restriction into this dialect,
            // or extend N5 to an isoelectronic carbon anion.
            let neutral_n=atom.atomic_number==7&&atom.formal_charge==0;
            let normal=if neutral_n {&[3,5][..]}else{main_group_valences(i32::from(atom.atomic_number))};
            if normal.is_empty(){return Ok(RadicalState::None);}
            let charge=i32::from(atom.formal_charge);
            let isoelectronic=i32::from(atom.atomic_number)-charge;
            let allowed=main_group_valences(isoelectronic);
            let capacity=if neutral_n {Some(5)}else if atom.atomic_number==1&&atom.formal_charge==1 {Some(0)}else{allowed.last().copied()};
            let mut bonding=i32::from(hydrogens[index]);let mut aromatic=0;let mut degree=0;let mut coordinated=false;
            for bond in &self.bonds {if bond.left==index||bond.right==index {
                degree+=1;
                bonding+=match bond.kind {
                    BondKind::Single=>1,BondKind::Double=>2,BondKind::Triple=>3,BondKind::Quadruple=>4,
                    BondKind::Aromatic=>{aromatic+=1;1},
                    // RDKit SMILES dative convention: acceptor contributes1,
                    // donor0; preserve original direction and original H count.
                    BondKind::Dative=>{coordinated=true;i32::from(bond.dative_direction.is_some_and(|(_,to)|to==index))},
                };
            }}
            // OpenSMILES aromatic donor roles: C/B and pyridinic N/P/As
            // carry a pi contribution; neutral H/substituted donor N does not.
            // Exocyclic valence can consume that contribution. This does not
            // validate arbitrary aromatic systems or nonstandard lowercase radicals.
            if atom.aromatic&&(matches!(atom.atomic_number,5|6)
                ||matches!(atom.atomic_number,7|15|33)&&(charge>0||charge==0&&hydrogens[index]==0&&degree==2)
                // Pyrylium-family O/S/Se(+1) use a ring pi bond, unlike
                // the neutral two-electron donors. Preserve equivalence to
                // explicit Kekule [O+]1=CC=CC=C1 (same for S/Se).
                ||matches!(atom.atomic_number,8|16|34)&&charge==1&&degree==2&&hydrogens[index]==0) {
                bonding+=(aromatic/2).min(capacity.unwrap_or(bonding+aromatic/2).saturating_sub(bonding).max(0));
            }
            if let Some(maximum)=capacity {if bonding>maximum {
                if coordinated{return Err(AdapterFailure::Unsupported(format!("atom {} coordinate bonding needs explicit electronic state",index+1)));}
                return Err(AdapterFailure::Invalid(format!("SMILES gives bracket atom {} valence {bonding} above the supported charge-specific maximum {maximum}",index+1)));
            }}
            let shell=if atom.atomic_number<=2 {2}else{8};
            let mut vacancies=shell-outer-bonding+charge;
            if vacancies<0 {
                vacancies=0;
                if normal.len()>1 {if let Some(value)=normal.iter().map(|v|v-bonding+charge).find(|v|*v>=0){vacancies=value;}}
            }
            let early=outer-bonding-charge;if early>=0 {vacancies=vacancies.min(early);}
            match vacancies {
                0=>Ok(RadicalState::None),1=>Ok(RadicalState::Doublet),
                _=>Err(AdapterFailure::Unsupported(format!("atom {} has {vacancies} valence-model radical electrons; plain SMILES does not establish the singlet/triplet or higher spin state required by GraphV1; provide an explicit complete graph",index+1))),
            }
        }).collect()
    }

    fn hydrogen_counts(&self) -> Result<Vec<u8>, String> {
        let mut valence = vec![0usize; self.atoms.len()];
        for bond in &self.bonds {
            let order = match bond.kind {
                BondKind::Single => 1,
                BondKind::Double => 2,
                BondKind::Triple => 3,
                BondKind::Quadruple => 4,
                BondKind::Aromatic => 1,
                BondKind::Dative => 0,
            };
            valence[bond.left] += order;
            valence[bond.right] += order;
        }
        self.atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| {
                if let Some(explicit) = atom.explicit_hydrogens {
                    return Ok(explicit);
                }
                if atom.bracketed {
                    return Ok(0);
                }
                // Daylight SMILES 3.4.1/3.4.3: bare aromatic n does not
                // carry pyrrolic H. [nH] was handled explicitly above; an
                // external H atom is already represented by its own bond.
                if atom.aromatic && atom.atomic_number == 7 {
                    return Ok(0);
                }
                let Some(default_valence) =
                    default_valence(atom.atomic_number, atom.aromatic, atom.formal_charge)
                else {
                    return Ok(0);
                };
                if valence[index] > default_valence {
                    if allows_rdkit_high_valence(atom) {
                        return Ok(0);
                    }
                    return Err(format!(
                        "SMILES gives atom {} an unsupported valence",
                        index + 1
                    ));
                }
                Ok((default_valence - valence[index]) as u8)
            })
            .collect()
    }

    fn bond_order_sum(&self, atom_index: usize) -> usize {
        self.bonds
            .iter()
            .filter(|bond| bond.left == atom_index || bond.right == atom_index)
            .map(|bond| match bond.kind {
                BondKind::Single => 1,
                BondKind::Double => 2,
                BondKind::Triple => 3,
                BondKind::Quadruple => 4,
                BondKind::Aromatic => 1,
                BondKind::Dative => 0,
            })
            .sum()
    }

    fn stereo_elements(&self, hydrogens: &[u8]) -> Vec<StereoElementV1> {
        let mut stereo = Vec::new();
        for (index, atom) in self.atoms.iter().enumerate() {
            let Some(parity) = atom.chiral else {
                continue;
            };
            // Every ring has closed before finish_graph. The virtual H is
            // the incoming ligand at a component start, otherwise it follows
            // the incoming atom (Daylight SMILES 3.3.3).
            let mut references = self.chiral_ligands[index].iter()
                .map(|r| r.clone().expect("closed ring ligand")).collect::<Vec<_>>();
            if hydrogens[index] > 0 {
                let incoming = usize::from(!self.component_starts.contains(&index));
                references.insert(incoming, StereoReferenceV1::ImplicitHydrogen);
            }
            debug_assert_eq!(references.len(), 4);
            stereo.push(StereoElementV1::Tetrahedral {
                id: format!("st{}", stereo.len() + 1),
                center: atom_id(index),
                references: references.try_into().expect("checked tetrahedral arity"),
                parity,
            });
        }
        for (bond_index, bond) in self.bonds.iter().enumerate() {
            if bond.kind != BondKind::Double {
                continue;
            }
            let left_directional = self.bonds.iter().enumerate().find(|(index, candidate)| {
                *index != bond_index
                    && candidate.direction.is_some()
                    && (candidate.left == bond.left || candidate.right == bond.left)
            });
            let right_directional = self.bonds.iter().enumerate().find(|(index, candidate)| {
                *index != bond_index
                    && candidate.direction.is_some()
                    && (candidate.left == bond.right || candidate.right == bond.right)
            });
            let (Some((_, left_ref)), Some((_, right_ref))) = (left_directional, right_directional)
            else {
                continue;
            };
            let Some(left_direction) = left_ref.direction else {
                continue;
            };
            let Some(right_direction) = right_ref.direction else {
                continue;
            };
            let Some(left_atom) = other_atom(left_ref, bond.left) else {
                continue;
            };
            let Some(right_atom) = other_atom(right_ref, bond.right) else {
                continue;
            };
            stereo.push(StereoElementV1::DoubleBond {
                id: format!("st{}", stereo.len() + 1),
                bond: bond_id(bond_index),
                left_reference: atom_id(left_atom),
                right_reference: atom_id(right_atom),
                relation: if left_direction == right_direction {
                    DoubleBondRelationV1::Opposite
                } else {
                    DoubleBondRelationV1::Together
                },
            });
        }
        stereo
    }

    fn peek(&self) -> Option<char> {
        self.chars.get(self.cursor).copied()
    }

    fn bump(&mut self) -> Option<char> {
        let value = self.peek()?;
        self.cursor += 1;
        Some(value)
    }
}

fn parse_ring_label(chars: &[char]) -> Result<(usize, usize), String> {
    if chars[0] == '%' {
        if chars.len() < 3 || !chars[1].is_ascii_digit() || !chars[2].is_ascii_digit() {
            return Err("percent ring label requires two digits".into());
        }
        let value = chars[1].to_digit(10).unwrap() * 10 + chars[2].to_digit(10).unwrap();
        Ok((value as usize, 3))
    } else {
        Ok((chars[0].to_digit(10).unwrap() as usize, 1))
    }
}

fn components_for(atom_count: usize, bonds: &[ParsedBond]) -> Vec<ComponentV1> {
    let mut adjacency = vec![Vec::new(); atom_count];
    for bond in bonds {
        adjacency[bond.left].push(bond.right);
        adjacency[bond.right].push(bond.left);
    }
    let mut seen = vec![false; atom_count];
    let mut components = Vec::new();
    for start in 0..atom_count {
        if seen[start] {
            continue;
        }
        let mut stack = vec![start];
        seen[start] = true;
        let mut atoms = Vec::new();
        while let Some(node) = stack.pop() {
            atoms.push(atom_id(node));
            for &neighbor in &adjacency[node] {
                if !seen[neighbor] {
                    seen[neighbor] = true;
                    stack.push(neighbor);
                }
            }
        }
        atoms.sort();
        components.push(ComponentV1 {
            id: format!("c{}", components.len() + 1),
            atoms,
            count: 1,
        });
    }
    components
}

fn other_atom(bond: &ParsedBond, atom: usize) -> Option<usize> {
    if bond.left == atom {
        Some(bond.right)
    } else if bond.right == atom {
        Some(bond.left)
    } else {
        None
    }
}

// RDKit Book allowed-valence table / frozen main-group adapter policy.
// Unlisted transition/variable-valence metals carry no inferred radical
// center here; this is not an assertion about their total quantum spin.
fn main_group_valences(z:i32)->&'static [i32] {match z {
    1=>&[1],2|10|18|36|86=>&[0],5|13|31|49=>&[3],6|14|32=>&[4],7=>&[3],8=>&[2],9|17|35=>&[1],
    15|33|51|83=>&[3,5],16|34|52|84=>&[2,4,6],50|82=>&[2,4],53|85=>&[1,3,5],54=>&[0,2,4,6],_=>&[],
}}
fn main_group_outer_electrons(z:u8)->Option<i32> {Some(match z {
    1=>1,2=>2,5|13|31|49=>3,6|14|32|50|82=>4,7|15|33|51|83=>5,8|16|34|52|84=>6,
    9|17|35|53|85=>7,10|18|36|54|86=>8,_=>return None,
})}

fn default_valence(atomic_number: u8, aromatic: bool, charge: i16) -> Option<usize> {
    if charge != 0 {
        return None;
    }
    match (atomic_number, aromatic) {
        (6, true) => Some(3),
        (7, true) => Some(3),
        (8, true) => Some(2),
        // OpenSMILES 3.1.5/3.5.2: thiophene sulfur has two aromatic
        // neighbours and no implicit H; do not use a trivalent S default.
        (16, true) => Some(2),
        (15 | 33 | 34, true) => Some(3),
        (5, false) => Some(3),
        (6, false) => Some(4),
        (7, false) => Some(3),
        (8, false) => Some(2),
        (14, false) => Some(4),
        (15, false) => Some(3),
        (16, false) => Some(2),
        (32 | 34 | 50 | 52 | 82 | 84, false) => Some(2),
        (9 | 17 | 35 | 53 | 85, false) => Some(1),
        _ => None,
    }
}

fn allows_rdkit_high_valence(atom: &ParsedAtom) -> bool {
    atom.aromatic
        || matches!(
            atom.atomic_number,
            // Period 3+ p-block elements commonly appear in RDKit-accepted
            // expanded-valence SMILES such as phosphates, sulfoxides,
            // sulfones, halogen oxides, selenoxides, telluroxides, and the
            // heavier group 14/15/16 analogues. Keep C/B/N/O/F outside this
            // escape hatch so genuinely impossible organic skeletons like
            // C#C#C remain parser errors.
            14 | 15 | 16 | 17 | 32 | 33 | 34 | 35 | 50 | 51 | 52 | 53 | 82 | 83 | 84 | 85
        )
}

fn canonical_symbol(symbol: &str) -> String {
    if symbol == "*" {
        return "*".into();
    }
    let mut chars = symbol.chars();
    let Some(first) = chars.next() else {
        return String::new();
    };
    format!(
        "{}{}",
        first.to_ascii_uppercase(),
        chars.as_str().to_ascii_lowercase()
    )
}

fn atomic_number(symbol: &str) -> Option<u8> {
    const ELEMENTS: [&str; 119] = [
        "*", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P",
        "S", "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
        "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh",
        "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
        "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re",
        "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
        "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db",
        "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
    ];
    ELEMENTS
        .iter()
        .position(|value| *value == symbol)
        .map(|value| value as u8)
}

/// Serialize the supported neutral connected C/N/O/S/Se/Te/F/Cl/Br/I graph to noncanonical SMILES.
/// The output is an adapter representation only; atom ordering has no nomenclature meaning.
pub fn to_smiles(graph: &ChemicalGraphV1) -> Result<String, String> {
    graph.validate()?;
    if graph.components.len() != 1 || graph.components[0].count != 1 {
        return Err("SMILES serializer currently supports one connected component".into());
    }
    if graph.atoms.iter().any(|atom| {
        !matches!(
            atom.atomic_number,
            6 | 7 | 8 | 9 | 16 | 17 | 34 | 35 | 52 | 53
        ) || atom.isotope.is_some()
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
    }) || !graph.stereo.is_empty()
    {
        return Err(
            "SMILES serializer currently supports neutral unstereogenic organic main-group atoms only"
                .into(),
        );
    }
    let by_id: HashMap<&str, usize> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect();
    let mut adjacency = vec![Vec::<(usize, BondKind)>::new(); graph.atoms.len()];
    for bond in &graph.bonds {
        if !matches!(
            bond.kind,
            BondKind::Single | BondKind::Double | BondKind::Triple
        ) {
            return Err("unsupported bond kind in SMILES serializer".into());
        }
        let left = by_id[bond.atoms[0].as_str()];
        let right = by_id[bond.atoms[1].as_str()];
        adjacency[left].push((right, bond.kind));
        adjacency[right].push((left, bond.kind));
    }
    for neighbors in &mut adjacency {
        neighbors.sort_by_key(|(node, _)| *node);
    }

    let mut parent = vec![None; graph.atoms.len()];
    let mut seen = vec![false; graph.atoms.len()];
    let mut tree_edges = HashSet::new();
    fn build_tree(
        node: usize,
        adjacency: &[Vec<(usize, BondKind)>],
        parent: &mut [Option<usize>],
        seen: &mut [bool],
        tree_edges: &mut HashSet<(usize, usize)>,
    ) {
        seen[node] = true;
        for &(neighbor, _) in &adjacency[node] {
            if !seen[neighbor] {
                parent[neighbor] = Some(node);
                tree_edges.insert(edge_key(node, neighbor));
                build_tree(neighbor, adjacency, parent, seen, tree_edges);
            }
        }
    }
    build_tree(0, &adjacency, &mut parent, &mut seen, &mut tree_edges);
    if seen.iter().any(|value| !*value) {
        return Err("graph is disconnected".into());
    }

    let mut closures = BTreeMap::<(usize, usize), (usize, BondKind)>::new();
    let mut next_label = 1usize;
    for (left, neighbors) in adjacency.iter().enumerate() {
        for &(right, kind) in neighbors {
            let edge = edge_key(left, right);
            if left < right && !tree_edges.contains(&edge) {
                closures.insert(edge, (next_label, kind));
                next_label += 1;
            }
        }
    }

    fn render(
        node: usize,
        atoms: &[AtomV1],
        adjacency: &[Vec<(usize, BondKind)>],
        parent: &[Option<usize>],
        closures: &BTreeMap<(usize, usize), (usize, BondKind)>,
    ) -> String {
        let mut output = String::from(match atoms[node].atomic_number {
            6 => "C",
            7 => "N",
            8 => "O",
            9 => "F",
            16 => "S",
            17 => "Cl",
            34 => "Se",
            35 => "Br",
            52 => "Te",
            53 => "I",
            _ => unreachable!("validated serializer element"),
        });
        for (&(left, right), &(label, kind)) in closures {
            if node == left {
                output.push_str(bond_symbol(kind));
                output.push_str(&ring_label(label));
            } else if node == right {
                output.push_str(&ring_label(label));
            }
        }
        let children: Vec<(usize, BondKind)> = adjacency[node]
            .iter()
            .copied()
            .filter(|(neighbor, _)| parent[*neighbor] == Some(node))
            .collect();
        for (child, kind) in children {
            output.push('(');
            output.push_str(bond_symbol(kind));
            output.push_str(&render(child, atoms, adjacency, parent, closures));
            output.push(')');
        }
        output
    }
    Ok(render(0, &graph.atoms, &adjacency, &parent, &closures))
}

fn edge_key(left: usize, right: usize) -> (usize, usize) {
    (left.min(right), left.max(right))
}

fn atom_id(index: usize) -> String {
    format!("a{}", index + 1)
}

fn bond_id(index: usize) -> String {
    format!("b{}", index + 1)
}

fn bond_symbol(kind: BondKind) -> &'static str {
    match kind {
        BondKind::Single => "",
        BondKind::Double => "=",
        BondKind::Triple => "#",
        _ => "",
    }
}

fn ring_label(label: usize) -> String {
    if label < 10 {
        label.to_string()
    } else {
        format!("%{label:02}")
    }
}
