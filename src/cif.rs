//! Read and write mmCIF text.
//!
//! The reader parses CIF 1.1 text into blocks and categories. Each value
//! borrows from the input text, so a large file does not cause one
//! allocation for each value.
//!
//! The write functions add to a `String`, so one file can hold many
//! categories. Each category ends with a `#` line, as in the RCSB files.
//!
//! Neither part knows the dictionaries: the caller selects the categories
//! and the items. The exception is the `atom_site` section at the end, which
//! reads and writes the atoms of a structure.

use std::borrow::Cow;
use std::collections::BTreeSet;
use std::fmt::{self, Write};

use crate::structure::{assign_parameters, element_from_name, Atom, Molecule};

/// An error from [`parse`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ParseError {
    /// The text does not start with a `data_` block, so it is not CIF.
    NoDataBlock,
    /// The text is CIF, but it has a syntax error on this line.
    Syntax { line: usize, message: String },
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ParseError::NoDataBlock => write!(f, "the text has no data_ block"),
            ParseError::Syntax { line, message } => write!(f, "line {line}: {message}"),
        }
    }
}

/// One data block: a name and its categories.
#[derive(Debug)]
pub struct Block<'a> {
    pub name: &'a str,
    categories: Vec<Category<'a>>,
}

impl<'a> Block<'a> {
    /// Find a category by its name, for example `atom_site`. CIF names do not
    /// use case, so `ATOM_SITE` also finds it.
    pub fn category(&self, name: &str) -> Option<&Category<'a>> {
        self.categories
            .iter()
            .find(|c| c.name.eq_ignore_ascii_case(name))
    }

    fn category_mut(&mut self, name: &str) -> Option<&mut Category<'a>> {
        self.categories
            .iter_mut()
            .find(|c| c.name.eq_ignore_ascii_case(name))
    }
}

/// One category as a table. A category written as `_cat.item value` pairs
/// is a table with one row.
#[derive(Debug)]
pub struct Category<'a> {
    pub name: &'a str,
    items: Vec<&'a str>,
    /// The values row by row. `None` is `?` or `.` without quotes.
    values: Vec<Option<&'a str>>,
}

impl<'a> Category<'a> {
    /// Give the column index of an item, for example `Cartn_x`.
    pub fn column(&self, item: &str) -> Option<usize> {
        self.items.iter().position(|i| i.eq_ignore_ascii_case(item))
    }

    pub fn row_count(&self) -> usize {
        self.values.len() / self.items.len()
    }

    /// Give the rows. Each row has one value for each item.
    pub fn rows(&self) -> impl Iterator<Item = &[Option<&'a str>]> {
        self.values.chunks(self.items.len())
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Token<'a> {
    DataBlock(&'a str),
    Loop,
    Tag(&'a str),
    /// A value. `None` is `?` or `.` without quotes.
    Value(Option<&'a str>),
}

struct Lexer<'a> {
    text: &'a str,
    pos: usize,
}

impl<'a> Lexer<'a> {
    fn error(&self, message: impl Into<String>) -> ParseError {
        self.error_at(self.pos, message)
    }

    fn error_at(&self, pos: usize, message: impl Into<String>) -> ParseError {
        ParseError::Syntax {
            line: line_at(self.text, pos),
            message: message.into(),
        }
    }

    fn at_line_start(&self, pos: usize) -> bool {
        pos == 0 || self.text.as_bytes()[pos - 1] == b'\n'
    }

    /// Go past whitespace and comments.
    fn skip_blank(&mut self) {
        let bytes = self.text.as_bytes();
        while self.pos < bytes.len() {
            match bytes[self.pos] {
                b' ' | b'\t' | b'\r' | b'\n' => self.pos += 1,
                b'#' => {
                    self.pos = self.text[self.pos..]
                        .find('\n')
                        .map_or(bytes.len(), |n| self.pos + n);
                }
                _ => break,
            }
        }
    }

    fn next_token(&mut self) -> Result<Option<Token<'a>>, ParseError> {
        self.skip_blank();
        let bytes = self.text.as_bytes();
        let Some(&first) = bytes.get(self.pos) else {
            return Ok(None);
        };

        // A text field: from a line that starts with ';' to the next one.
        if first == b';' && self.at_line_start(self.pos) {
            let start = self.pos + 1;
            let end = self.text[start..]
                .find("\n;")
                .map(|n| start + n)
                .ok_or_else(|| self.error("the text field has no closing ';' line"))?;
            self.pos = end + 2;
            let value = self.text[start..end].strip_suffix('\r');
            return Ok(Some(Token::Value(Some(
                value.unwrap_or(&self.text[start..end]),
            ))));
        }

        // A quoted value ends at the same quote character, when whitespace
        // or the end of the text comes after it.
        if first == b'\'' || first == b'"' {
            let start = self.pos + 1;
            let mut i = start;
            loop {
                match bytes.get(i) {
                    None | Some(b'\n') => {
                        return Err(self.error("the quoted value has no closing quote"));
                    }
                    Some(&c)
                        if c == first
                            && bytes.get(i + 1).is_none_or(|n| n.is_ascii_whitespace()) =>
                    {
                        self.pos = i + 1;
                        return Ok(Some(Token::Value(Some(&self.text[start..i]))));
                    }
                    Some(_) => i += 1,
                }
            }
        }

        let start = self.pos;
        while self.pos < bytes.len() && !bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
        let word = &self.text[start..self.pos];

        Ok(Some(if starts_with_ignore_case(word, "data_") {
            Token::DataBlock(&word[5..])
        } else if word.eq_ignore_ascii_case("loop_") {
            Token::Loop
        } else if is_reserved(word) {
            self.pos = start;
            return Err(self.error(format!("'{word}' is not supported in mmCIF data")));
        } else if first == b'_' {
            Token::Tag(word)
        } else if word == "?" || word == "." {
            Token::Value(None)
        } else {
            Token::Value(Some(word))
        }))
    }
}

/// Tell if a bare word is a CIF keyword: a `data_`, `save_`, `global_` or
/// `stop_` word, or `loop_`. The writer quotes these words.
fn is_reserved(word: &str) -> bool {
    word.eq_ignore_ascii_case("loop_")
        || ["data_", "save_", "global_", "stop_"]
            .into_iter()
            .any(|prefix| starts_with_ignore_case(word, prefix))
}

/// CIF keywords are not case sensitive.
fn starts_with_ignore_case(word: &str, prefix: &str) -> bool {
    word.get(..prefix.len())
        .is_some_and(|p| p.eq_ignore_ascii_case(prefix))
}

fn line_at(text: &str, pos: usize) -> usize {
    text[..pos.min(text.len())].matches('\n').count() + 1
}

/// Split `_category.item` into its two names.
fn split_tag(tag: &str) -> Option<(&str, &str)> {
    tag[1..].split_once('.')
}

/// Parse CIF text into its data blocks.
pub fn parse(text: &str) -> Result<Vec<Block<'_>>, ParseError> {
    let mut lexer = Lexer { text, pos: 0 };
    let mut blocks: Vec<Block> = Vec::new();
    // A token that the loop reader took, but that starts the next statement.
    let mut pending: Option<Token> = None;

    loop {
        let token = match pending.take() {
            Some(token) => token,
            None => match lexer.next_token()? {
                Some(token) => token,
                None => break,
            },
        };

        if let Token::DataBlock(name) = token {
            blocks.push(Block {
                name,
                categories: Vec::new(),
            });
            continue;
        }
        let Some(block) = blocks.last_mut() else {
            return Err(ParseError::NoDataBlock);
        };

        match token {
            Token::Tag(tag) => {
                let (category, item) = split_tag(tag)
                    .ok_or_else(|| lexer.error(format!("the tag {tag} has no category")))?;
                let value = match lexer.next_token()? {
                    Some(Token::Value(value)) => value,
                    _ => return Err(lexer.error(format!("the tag {tag} has no value"))),
                };
                add_pair(block, category, item, value).map_err(|m| lexer.error(m))?;
            }
            Token::Loop => {
                // Errors about the whole loop show the line of loop_.
                let start = lexer.pos;
                let mut name = None;
                let mut items = Vec::new();
                let mut values = Vec::new();
                loop {
                    match lexer.next_token()? {
                        Some(Token::Tag(tag)) if values.is_empty() => {
                            let (category, item) = split_tag(tag).ok_or_else(|| {
                                lexer.error(format!("the tag {tag} has no category"))
                            })?;
                            match name {
                                None => name = Some(category),
                                Some(n) if n.eq_ignore_ascii_case(category) => {}
                                Some(n) => {
                                    return Err(lexer
                                        .error(format!("the loop of {n} also has the tag {tag}")))
                                }
                            }
                            items.push(item);
                        }
                        Some(Token::Value(value)) if !items.is_empty() => values.push(value),
                        other => {
                            pending = other;
                            break;
                        }
                    }
                }
                let name = name.ok_or_else(|| lexer.error_at(start, "the loop has no tags"))?;
                if values.is_empty() || values.len() % items.len() != 0 {
                    return Err(lexer.error_at(
                        start,
                        format!(
                            "the loop of {name} has {} values for {} tags",
                            values.len(),
                            items.len()
                        ),
                    ));
                }
                if block.category(name).is_some() {
                    return Err(
                        lexer.error_at(start, format!("the category {name} occurs two times"))
                    );
                }
                block.categories.push(Category {
                    name,
                    items,
                    values,
                });
            }
            Token::Value(_) => return Err(lexer.error("a value has no tag")),
            Token::DataBlock(_) => unreachable!("handled above"),
        }
    }

    if blocks.is_empty() {
        return Err(ParseError::NoDataBlock);
    }
    Ok(blocks)
}

/// Add one `_category.item value` pair to the one-row category.
fn add_pair<'a>(
    block: &mut Block<'a>,
    category: &'a str,
    item: &'a str,
    value: Option<&'a str>,
) -> Result<(), String> {
    match block.category_mut(category) {
        Some(c) if c.row_count() != 1 => Err(format!(
            "the category {category} has a loop and also a single item"
        )),
        Some(c) if c.column(item).is_some() => {
            Err(format!("the item _{category}.{item} occurs two times"))
        }
        Some(c) => {
            c.items.push(item);
            c.values.push(value);
            Ok(())
        }
        None => {
            block.categories.push(Category {
                name: category,
                items: vec![item],
                values: vec![value],
            });
            Ok(())
        }
    }
}

/// One mmCIF value.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Value {
    /// `?`: the value is not known.
    Unknown,
    /// `.`: the item does not apply to this row.
    NotApplicable,
    /// Text or a number. The writer adds quotes when the text needs them.
    Text(String),
}

impl From<&str> for Value {
    fn from(text: &str) -> Self {
        Value::Text(text.to_string())
    }
}

impl From<String> for Value {
    fn from(text: String) -> Self {
        Value::Text(text)
    }
}

impl Value {
    fn render(&self) -> Cow<'_, str> {
        match self {
            Value::Unknown => Cow::Borrowed("?"),
            Value::NotApplicable => Cow::Borrowed("."),
            Value::Text(text) => quote(text),
        }
    }
}

/// Tell if a bare word can be read as something other than text: a null, a
/// keyword, a tag or a comment. RCSB also quotes each value that has a quote
/// character (for example `"O5'"`), because some parsers need it.
fn needs_quotes(text: &str) -> bool {
    text.is_empty()
        || text == "?"
        || text == "."
        || text.starts_with(['_', '#', '$', '[', ']', ';'])
        || text.contains(|c: char| c.is_whitespace() || c == '\'' || c == '"')
        || is_reserved(text)
}

/// Give the text as one mmCIF token. A text with a line break, or with both
/// quote characters, becomes a text field between `;` lines.
fn quote(text: &str) -> Cow<'_, str> {
    if !text.contains('\n') && !needs_quotes(text) {
        return Cow::Borrowed(text);
    }
    if text.contains('\n') || (text.contains('\'') && text.contains('"')) {
        return Cow::Owned(format!("\n;{text}\n;"));
    }
    if text.contains('\'') {
        Cow::Owned(format!("\"{text}\""))
    } else {
        Cow::Owned(format!("'{text}'"))
    }
}

/// Start a data block. The name cannot have spaces.
pub fn data_block(out: &mut String, name: &str) {
    let _ = writeln!(out, "data_{name}\n#");
}

/// Write a category that has one row, as `_category.item value` lines.
pub fn write_items(out: &mut String, category: &str, items: &[(&str, Value)]) {
    let width = items.iter().map(|(name, _)| name.len()).max().unwrap_or(0);
    for (name, value) in items {
        let tag = format!("_{category}.{name}");
        let _ = writeln!(
            out,
            "{tag:<pad$} {}",
            value.render(),
            pad = category.len() + width + 2
        );
    }
    out.push_str("#\n");
}

/// Write a category that has many rows, as a `loop_`. Each row must have one
/// value for each column.
pub fn write_loop(out: &mut String, category: &str, columns: &[&str], rows: &[Vec<Value>]) {
    write_loop_header(out, category, columns);
    for row in rows {
        debug_assert_eq!(row.len(), columns.len(), "_{category}: wrong row length");
        let line: Vec<Cow<str>> = row.iter().map(Value::render).collect();
        out.push_str(&line.join(" "));
        out.push('\n');
    }
    out.push_str("#\n");
}

/// Start a `loop_`. The caller writes the rows and the closing `#` line.
pub fn write_loop_header(out: &mut String, category: &str, columns: &[&str]) {
    out.push_str("loop_\n");
    for column in columns {
        let _ = writeln!(out, "_{category}.{column}");
    }
}

// The atom_site category: read one chain of a structure, and write models.

/// Make the message for a CIF parse error. Text without a `data_` block is
/// usually a PDB file, so the message tells the user how to convert it.
fn read_error(source: &str, error: ParseError) -> String {
    match error {
        ParseError::NoDataBlock => format!(
            "{source}: gdock reads mmCIF only. Convert the file first, \
             for example: gemmi convert {source} structure.cif"
        ),
        error => format!("{source}: cannot read the mmCIF file: {error}"),
    }
}

/// The `atom_site` columns that gdock reads.
struct AtomSiteColumns {
    group: Option<usize>,
    id: Option<usize>,
    element: Option<usize>,
    name: usize,
    altloc: Option<usize>,
    resname: usize,
    chain: usize,
    resseq: usize,
    icode: Option<usize>,
    x: usize,
    y: usize,
    z: usize,
    occupancy: Option<usize>,
    tempfactor: Option<usize>,
    model: Option<usize>,
}

impl AtomSiteColumns {
    /// Find the columns. The chain and the residue number come from the
    /// `auth_*` items, so they agree with the numbers in the restraints.
    fn find(atoms: &Category, source: &str) -> Result<Self, String> {
        let required = |items: &[&str]| {
            items
                .iter()
                .find_map(|item| atoms.column(item))
                .ok_or_else(|| format!("{source}: the atom_site category has no {} item", items[0]))
        };
        Ok(AtomSiteColumns {
            group: atoms.column("group_PDB"),
            id: atoms.column("id"),
            element: atoms.column("type_symbol"),
            name: required(&["label_atom_id", "auth_atom_id"])?,
            altloc: atoms.column("label_alt_id"),
            resname: required(&["label_comp_id", "auth_comp_id"])?,
            chain: required(&["auth_asym_id", "label_asym_id"])?,
            resseq: required(&["auth_seq_id", "label_seq_id"])?,
            icode: atoms.column("pdbx_PDB_ins_code"),
            x: required(&["Cartn_x"])?,
            y: required(&["Cartn_y"])?,
            z: required(&["Cartn_z"])?,
            occupancy: atoms.column("occupancy"),
            tempfactor: atoms.column("B_iso_or_equiv"),
            model: atoms.column("pdbx_PDB_model_num"),
        })
    }
}

/// The ATOM rows of one model. gdock docks one pose at a time, so it reads
/// the first model unless the caller names another. HETATM rows (water,
/// ligands) are not read.
struct AtomRows<'t, 'a> {
    columns: AtomSiteColumns,
    rows: Vec<&'t [Option<&'a str>]>,
}

impl<'a> AtomRows<'_, 'a> {
    fn chain(&self, row: &[Option<&'a str>]) -> &'a str {
        row[self.columns.chain].unwrap_or("")
    }

    /// Give the chains, in the sequence of the file.
    fn chains(&self) -> Vec<String> {
        let mut chains: Vec<String> = Vec::new();
        for row in &self.rows {
            let chain = self.chain(row);
            if !chains.iter().any(|c| c == chain) {
                chains.push(chain.to_string());
            }
        }
        chains
    }
}

/// Give `None` if the block has no `atom_site` category. `wanted` is the
/// `pdbx_PDB_model_num` of the model to read; with `None` the function reads
/// the first model of the file.
fn atom_rows<'t, 'a>(
    block: &'t Block<'a>,
    source: &str,
    wanted: Option<&str>,
) -> Result<Option<AtomRows<'t, 'a>>, String> {
    let Some(atoms) = block.category("atom_site") else {
        return Ok(None);
    };
    let columns = AtomSiteColumns::find(atoms, source)?;
    let model = |row: &[Option<&'a str>]| columns.model.and_then(|m| row[m]);
    let first_model = atoms.rows().next().and_then(model);
    let keep = wanted.or(first_model);

    let rows = atoms
        .rows()
        .filter(|row| model(row) == keep)
        .filter(|row| columns.group.is_none_or(|g| row[g] == Some("ATOM")))
        .collect();

    Ok(Some(AtomRows { columns, rows }))
}

/// Read a number. `what` and `row` name the value in the error.
fn number<T: std::str::FromStr>(
    value: Option<&str>,
    what: &str,
    row: usize,
    source: &str,
) -> Result<T, String> {
    value.and_then(|v| v.parse().ok()).ok_or_else(|| {
        format!(
            "{source}: atom_site row {row}: the {what} value '{}' is not a number",
            value.unwrap_or("?")
        )
    })
}

fn first_char(value: Option<&str>) -> char {
    value.and_then(|s| s.chars().next()).unwrap_or(' ')
}

/// Make an Atom from one `atom_site` row.
fn atom_from_row(
    columns: &AtomSiteColumns,
    row: &[Option<&str>],
    index: usize,
    source: &str,
) -> Result<Atom, String> {
    let optional = |column: Option<usize>| column.and_then(|c| row[c]);
    let real = |column: Option<usize>, what: &str| -> Result<f32, String> {
        match optional(column) {
            None => Ok(1.0),
            value => number(value, what, index + 1, source),
        }
    };

    let mut atom = Atom::new();
    atom.serial = optional(columns.id)
        .and_then(|id| id.parse().ok())
        .unwrap_or(index as i32 + 1);
    atom.name = row[columns.name].unwrap_or("").to_string();
    atom.altloc = first_char(optional(columns.altloc));
    atom.resname = row[columns.resname].unwrap_or("").to_string();
    atom.chainid = row[columns.chain].unwrap_or("").to_string();
    atom.resseq = number(row[columns.resseq], "residue number", index + 1, source)?;
    atom.icode = first_char(optional(columns.icode));
    atom.x = number(row[columns.x], "Cartn_x", index + 1, source)?;
    atom.y = number(row[columns.y], "Cartn_y", index + 1, source)?;
    atom.z = number(row[columns.z], "Cartn_z", index + 1, source)?;
    atom.occupancy = real(columns.occupancy, "occupancy")?;
    atom.tempfactor = real(columns.tempfactor, "B_iso_or_equiv")?;
    atom.element = match optional(columns.element) {
        Some(element) => element.to_string(),
        None => element_from_name(&atom.name),
    };

    assign_parameters(&mut atom);
    Ok(atom)
}

/// Parse the text and give its first data block.
pub(crate) fn first_block<'a>(content: &'a str, source: &str) -> Result<Block<'a>, String> {
    let blocks = parse(content).map_err(|e| read_error(source, e))?;
    Ok(blocks
        .into_iter()
        .next()
        .expect("parse gives at least one block"))
}

/// Select the chains to read. An empty `wanted` means the single chain of the
/// file, and an error if the file has more than one. Every error shows the
/// chains of the file.
fn resolve_chains<'a>(
    chains: &'a [String],
    wanted: &[&'a str],
    source: &str,
) -> Result<Vec<&'a str>, String> {
    if chains.is_empty() {
        return Err(format!("{source}: the file has no ATOM records"));
    }
    if wanted.is_empty() {
        return match chains.len() {
            1 => Ok(vec![&chains[0]]),
            _ => Err(format!(
                "{source}: the file has more than one chain ({}). Give the chains, \
                 for example {source}:{}",
                chains.join(", "),
                chains[0]
            )),
        };
    }
    // Name every missing chain, not only the first one.
    let missing: Vec<&str> = wanted
        .iter()
        .filter(|w| !chains.iter().any(|c| c == *w))
        .copied()
        .collect();
    if !missing.is_empty() {
        return Err(format!(
            "{source}: the file has no chain {}. It has these chains: {}",
            missing
                .iter()
                .map(|c| format!("'{c}'"))
                .collect::<Vec<String>>()
                .join(", "),
            chains.join(", ")
        ));
    }
    Ok(wanted.to_vec())
}

/// Read chains of the first model from mmCIF text. The `chains` are
/// `auth_asym_id` values. An empty slice reads the single chain of the file.
pub fn read_molecule(content: &str, source: &str, chains: &[&str]) -> Result<Molecule, String> {
    let block = first_block(content, source)?;
    let Some(atoms) = atom_rows(&block, source, None)? else {
        return Err(format!("{source}: the file has no ATOM records"));
    };
    let in_file = atoms.chains();
    let wanted = resolve_chains(&in_file, chains, source)?;
    molecule_of(&atoms, &wanted, source)
}

/// Read one model of a parsed block, by its `pdbx_PDB_model_num`. With no
/// chain, the model gives all of its chains, in the sequence of the file:
/// a decoy model is then the whole complex.
pub fn read_model(
    block: &Block,
    source: &str,
    model_num: usize,
    chains: &[&str],
) -> Result<Molecule, String> {
    let wanted = model_num.to_string();
    let Some(atoms) = atom_rows(block, source, Some(&wanted))? else {
        return Err(format!("{source}: the file has no atom_site category"));
    };
    if atoms.rows.is_empty() {
        return Err(format!("{source}: the file has no model {model_num}"));
    }
    let molecule = molecule_of(&atoms, chains, source)?;
    // The chain list costs another pass over the rows, so build it only to
    // report that the model does not hold the chains.
    if molecule.0.is_empty() {
        resolve_chains(&atoms.chains(), chains, source)?;
    }
    Ok(molecule)
}

/// The atoms of `rows`, with only the named chains. An empty `wanted` keeps
/// every chain.
fn molecule_of(rows: &AtomRows, wanted: &[&str], source: &str) -> Result<Molecule, String> {
    let mut molecule = Molecule::new();
    for (index, row) in rows.rows.iter().enumerate() {
        if wanted.is_empty() || wanted.contains(&rows.chain(row)) {
            molecule
                .0
                .push(atom_from_row(&rows.columns, row, index, source)?);
        }
    }
    Ok(molecule)
}

/// Give the chains of the mmCIF text that have ATOM records.
pub fn list_chains(content: &str, source: &str) -> Result<Vec<String>, String> {
    let block = first_block(content, source)?;
    Ok(atom_rows(&block, source, None)?.map_or_else(Vec::new, |atoms| atoms.chains()))
}

const ATOM_SITE_COLUMNS: [&str; 20] = [
    "group_PDB",
    "id",
    "type_symbol",
    "label_atom_id",
    "label_alt_id",
    "label_comp_id",
    "label_asym_id",
    "label_entity_id",
    "label_seq_id",
    "pdbx_PDB_ins_code",
    "Cartn_x",
    "Cartn_y",
    "Cartn_z",
    "occupancy",
    "B_iso_or_equiv",
    "auth_seq_id",
    "auth_comp_id",
    "auth_asym_id",
    "auth_atom_id",
    "pdbx_PDB_model_num",
];

/// Write the atoms of each model in one `atom_site` loop, then the categories
/// that `atom_site` points to: `atom_type`, `chem_comp`, `entity` and
/// `struct_asym`. The models get the numbers 1, 2, 3 and so on.
///
/// The `id` value continues across the models, because the mmCIF dictionary
/// makes each `_atom_site.id` unique in the category.
///
/// The dictionary makes the `label_*` items mandatory, but gdock does not
/// keep them from the input. They are derived here: the label chain is the
/// author chain, each chain is its own entity (numbered in the order the
/// chains first appear), and `label_seq_id` is `.` (not applicable). Only
/// ATOM rows are read, so each entity is a polymer.
///
/// Each model is an iterator over its atoms. A docked complex can then be
/// the receptor atoms chained with the ligand atoms, with no copy.
pub fn write_atoms<'a, M, A>(out: &mut String, models: M)
where
    M: IntoIterator<Item = A>,
    A: IntoIterator<Item = &'a Atom>,
{
    write_loop_header(out, "atom_site", &ATOM_SITE_COLUMNS);

    let mut id = 0;
    // A run has a few chains, so a list is faster than a map.
    let mut entities: Vec<&str> = Vec::new();
    let mut elements = BTreeSet::new();
    let mut residues = BTreeSet::new();
    for (index, model) in models.into_iter().enumerate() {
        for atom in model {
            id += 1;
            let chainid = atom.chainid.as_str();
            elements.insert(atom.element.as_str());
            residues.insert(atom.resname.as_str());
            let entity = match entities.iter().position(|&c| c == chainid) {
                Some(i) => i + 1,
                None => {
                    entities.push(chainid);
                    entities.len()
                }
            };
            let name = quote(&atom.name);
            let resname = quote(&atom.resname);
            let chain = text_or(&atom.chainid, "?");
            let element = text_or(&atom.element, "?");
            let _ = writeln!(
                out,
                "ATOM {id} {element} {name} {altloc} {resname} {chain} {entity} . \
                 {icode} {x:.3} {y:.3} {z:.3} {occupancy:.2} {tempfactor:.2} \
                 {resseq} {resname} {chain} {name} {model}",
                altloc = char_value(atom.altloc, "."),
                icode = char_value(atom.icode, "?"),
                x = atom.x,
                y = atom.y,
                z = atom.z,
                occupancy = atom.occupancy,
                tempfactor = atom.tempfactor,
                resseq = atom.resseq,
                model = index + 1,
            );
        }
    }
    out.push_str("#\n");

    let present = |text: &&str| !text.is_empty();
    let rows = elements.into_iter().filter(present).map(|e| vec![e.into()]);
    write_loop(out, "atom_type", &["symbol"], &rows.collect::<Vec<_>>());
    let rows = residues
        .into_iter()
        .filter(present)
        .map(|r| vec![r.into(), component_type(r).into()]);
    write_loop(out, "chem_comp", &["id", "type"], &rows.collect::<Vec<_>>());
    let rows = (1..=entities.len()).map(|n| vec![n.to_string().into(), "polymer".into()]);
    write_loop(out, "entity", &["id", "type"], &rows.collect::<Vec<_>>());
    let rows = entities
        .iter()
        .enumerate()
        .filter(|(_, chain)| !chain.is_empty())
        .map(|(i, chain)| vec![(*chain).into(), (i + 1).to_string().into()]);
    write_loop(
        out,
        "struct_asym",
        &["id", "entity_id"],
        &rows.collect::<Vec<_>>(),
    );
}

/// The `_chem_comp.type` of a residue name: the standard amino acids and
/// nucleotides by name, and `other` for the rest.
fn component_type(resname: &str) -> &'static str {
    match resname {
        "GLY" => "peptide linking",
        "ALA" | "ARG" | "ASN" | "ASP" | "CYS" | "GLN" | "GLU" | "HIS" | "ILE" | "LEU" | "LYS"
        | "MET" | "PHE" | "PRO" | "SER" | "THR" | "TRP" | "TYR" | "VAL" => "L-peptide linking",
        "DA" | "DC" | "DG" | "DT" => "DNA linking",
        "A" | "C" | "G" | "U" => "RNA linking",
        _ => "other",
    }
}

/// Give a text field as a token, or `empty` if the text is empty.
fn text_or<'a>(text: &'a str, empty: &'a str) -> Cow<'a, str> {
    if text.is_empty() {
        Cow::Borrowed(empty)
    } else {
        quote(text)
    }
}

/// Give a one-character field as a token. A blank character has no value, so
/// it becomes `empty`.
fn char_value(c: char, empty: &'static str) -> Cow<'static, str> {
    if c == ' ' {
        Cow::Borrowed(empty)
    } else {
        Cow::Owned(quote(&c.to_string()).into_owned())
    }
}

/// A dictionary that a file follows, for `_audit_conform`. The versions are
/// the ones that the output was checked against.
pub struct Dictionary {
    pub name: &'static str,
    pub version: &'static str,
    pub location: &'static str,
}

/// PDBx/mmCIF, the base dictionary of the PDB.
pub const PDBX: Dictionary = Dictionary {
    name: "mmcif_pdbx.dic",
    version: "5.420",
    location: "https://mmcif.wwpdb.org/dictionaries/ascii/mmcif_pdbx_v50.dic",
};

/// The `_software.pdbx_ordinal` of gdock in the header. Other categories,
/// such as `_ma_software_group`, point to it.
pub const GDOCK_SOFTWARE_ID: usize = 1;

/// Start a `data_gdock` block for a file that gdock writes. The block name
/// is also `_entry.id`. `_audit_conform` names the dictionary, and
/// `_software` names gdock.
pub fn write_header(out: &mut String, dictionary: &Dictionary) {
    const NAME: &str = "gdock";
    data_block(out, NAME);
    write_items(out, "entry", &[("id", NAME.into())]);
    write_items(
        out,
        "audit_conform",
        &[
            ("dict_name", dictionary.name.into()),
            ("dict_version", dictionary.version.into()),
            ("dict_location", dictionary.location.into()),
        ],
    );
    write_items(
        out,
        "software",
        &[
            ("pdbx_ordinal", GDOCK_SOFTWARE_ID.to_string().into()),
            ("name", "gdock".into()),
            ("version", env!("CARGO_PKG_VERSION").into()),
            ("classification", "model building".into()),
        ],
    );
}

impl Molecule {
    /// Give the atoms as an mmCIF file with one model.
    pub fn to_cif_string(&self) -> String {
        let mut out = String::new();
        write_header(&mut out, &PDBX);
        write_atoms(&mut out, [&self.0]);
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::structure::read_structure;

    fn one_block(text: &str) -> Block<'_> {
        parse(text).unwrap().into_iter().next().unwrap()
    }

    fn values<'a>(category: &Category<'a>) -> Vec<Vec<Option<&'a str>>> {
        category.rows().map(<[_]>::to_vec).collect()
    }

    #[test]
    fn parse_reads_pairs_into_one_row() {
        let block = one_block("data_x\n_entry.id 1ABC\n_entry.note 'two words'\n");

        assert_eq!(block.name, "x");
        let entry = block.category("entry").unwrap();
        assert_eq!(values(entry), [[Some("1ABC"), Some("two words")]]);
        assert_eq!(entry.column("NOTE"), Some(1));
    }

    #[test]
    fn parse_reads_a_loop() {
        let block =
            one_block("data_x\nloop_\n_atom_site.id\n_atom_site.label_alt_id\n1 .\n2 A\n# end\n");

        let atoms = block.category("atom_site").unwrap();
        assert_eq!(atoms.row_count(), 2);
        assert_eq!(values(atoms), [[Some("1"), None], [Some("2"), Some("A")]]);
    }

    #[test]
    fn parse_reads_quotes_and_nulls() {
        let block = one_block(
            "data_x\nloop_\n_t.a\n_t.b\n_t.c\n_t.d\n\
             \"O5'\" 'it's' '?' ?\n",
        );

        let t = block.category("t").unwrap();
        // A quote ends a value only when whitespace follows it.
        assert_eq!(values(t), [[Some("O5'"), Some("it's"), Some("?"), None]]);
    }

    #[test]
    fn parse_reads_a_text_field() {
        let block = one_block("data_x\n_t.a\n;line one\nline two\n;\n_t.b 2\n");

        let t = block.category("t").unwrap();
        assert_eq!(values(t), [[Some("line one\nline two"), Some("2")]]);
    }

    #[test]
    fn parse_keeps_a_hash_inside_a_word() {
        let block = one_block("data_x\n_t.a a#b # comment\n");

        assert_eq!(values(block.category("t").unwrap()), [[Some("a#b")]]);
    }

    #[test]
    fn parse_reads_two_loops_in_a_row() {
        let block = one_block("data_x\nloop_\n_a.x\n1\n2\nloop_\n_b.y\n3\n_c.z 4\n");

        assert_eq!(block.category("a").unwrap().row_count(), 2);
        assert_eq!(block.category("b").unwrap().row_count(), 1);
        assert_eq!(block.category("c").unwrap().row_count(), 1);
    }

    #[test]
    fn parse_reads_the_writer_output() {
        let mut text = String::new();
        data_block(&mut text, "round_trip");
        write_items(
            &mut text,
            "software",
            &[
                ("name", "gdock".into()),
                ("description", "'a\" b".into()),
                ("location", Value::Unknown),
            ],
        );

        let block = one_block(&text);
        assert_eq!(block.name, "round_trip");
        assert_eq!(
            values(block.category("software").unwrap()),
            [[Some("gdock"), Some("'a\" b"), None]]
        );
    }

    #[test]
    fn parse_rejects_text_that_is_not_cif() {
        let pdb =
            "ATOM      1  N   GLY A   1      27.340  24.430   2.614  1.00  9.67           N\n";

        assert_eq!(parse(pdb).unwrap_err(), ParseError::NoDataBlock);
        assert_eq!(parse("").unwrap_err(), ParseError::NoDataBlock);
    }

    #[test]
    fn parse_gives_the_line_of_a_syntax_error() {
        let cases = [
            (
                "data_x\nloop_\n_t.a\n_t.b\n1 2 3\n",
                2,
                "3 values for 2 tags",
            ),
            ("data_x\n_t.a 'open\n", 2, "no closing quote"),
            ("data_x\n_t.a\n;never closed\n", 3, "no closing ';'"),
            ("data_x\n_t.a 1\n_t.a 2\n", 3, "occurs two times"),
            ("data_x\nsave_frame\n", 2, "not supported"),
            ("data_x\n_t.a 1\nvalue\n", 3, "has no tag"),
        ];
        for (text, line, part) in cases {
            match parse(text).unwrap_err() {
                ParseError::Syntax { line: l, message } => {
                    assert_eq!(l, line, "{text:?}: {message}");
                    assert!(message.contains(part), "{text:?}: {message}");
                }
                e => panic!("{text:?}: {e:?}"),
            }
        }
    }

    #[test]
    fn quote_keeps_a_plain_word() {
        assert_eq!(quote("CA"), "CA");
        assert_eq!(quote("-12.5"), "-12.5");
    }

    #[test]
    fn quote_adds_quotes_when_the_text_needs_them() {
        assert_eq!(quote("two words"), "'two words'");
        assert_eq!(quote(""), "''");
        assert_eq!(quote("?"), "'?'");
        assert_eq!(quote("."), "'.'");
        assert_eq!(quote("_tag"), "'_tag'");
        assert_eq!(quote("#x"), "'#x'");
        assert_eq!(quote("loop_"), "'loop_'");
        assert_eq!(quote("DATA_x"), "'DATA_x'");
    }

    #[test]
    fn quote_selects_the_other_quote_character() {
        // A nucleotide atom name has a single quote.
        assert_eq!(quote("O5'"), "\"O5'\"");
        assert_eq!(quote("'O5"), "\"'O5\"");
        assert_eq!(quote("it's here"), "\"it's here\"");
    }

    #[test]
    fn quote_writes_a_text_field_when_quotes_cannot_work() {
        assert_eq!(quote("a\nb"), "\n;a\nb\n;");
        assert_eq!(quote("'a\" b"), "\n;'a\" b\n;");
    }

    #[test]
    fn write_items_aligns_the_values() {
        let mut out = String::new();
        write_items(
            &mut out,
            "software",
            &[
                ("name", "gdock".into()),
                ("version", "3.0.0".into()),
                ("description", "a test".into()),
                ("location", Value::NotApplicable),
            ],
        );
        assert_eq!(
            out,
            "_software.name        gdock\n\
             _software.version     3.0.0\n\
             _software.description 'a test'\n\
             _software.location    .\n\
             #\n"
        );
    }

    #[test]
    fn write_loop_writes_the_columns_and_the_rows() {
        let mut out = String::new();
        write_loop(
            &mut out,
            "ma_qa_metric_global",
            &["model_id", "metric_value"],
            &[
                vec!["1".into(), "1".into()],
                vec!["2".into(), Value::NotApplicable],
            ],
        );
        assert_eq!(
            out,
            "loop_\n_ma_qa_metric_global.model_id\n_ma_qa_metric_global.metric_value\n1 1\n2 .\n#\n"
        );
    }

    #[test]
    fn the_reader_sees_each_model_of_an_ensemble() {
        // pdbtbx 0.12 refused this file, because the atom ids continue across
        // the models. read_structure still reads the first model only.
        let text = crate::structure::read_mmcif("data/1l2y.cif.gz").unwrap();
        let blocks = parse(&text).unwrap();
        let atoms = blocks[0].category("atom_site").unwrap();
        let model = atoms.column("pdbx_PDB_model_num").unwrap();

        let models: std::collections::HashSet<_> = atoms.rows().map(|row| row[model]).collect();
        assert_eq!(models.len(), 38);
        assert_eq!(atoms.row_count(), 38 * 304);
    }

    #[test]
    fn the_writer_writes_each_item_that_the_reader_reads() {
        let molecule = read_structure("data/2oob.cif.gz", &["A"]).unwrap();
        let text = molecule.to_cif_string();
        let blocks = parse(&text).unwrap();
        let atoms = blocks[0].category("atom_site").unwrap();

        let columns = AtomSiteColumns::find(atoms, "copy.cif").unwrap();
        let optional = [
            columns.group,
            columns.id,
            columns.element,
            columns.altloc,
            columns.icode,
            columns.occupancy,
            columns.tempfactor,
            columns.model,
        ];
        assert!(optional.iter().all(Option::is_some));
    }

    #[test]
    fn a_chain_id_with_more_than_one_character_reads_back_the_same() {
        let mut molecule = read_structure("data/2oob.cif.gz", &["A"]).unwrap();
        for atom in &mut molecule.0 {
            atom.chainid = "AA".to_string();
        }

        let text = molecule.to_cif_string();
        let copy = read_molecule(&text, "copy.cif", &["AA"]).unwrap();

        assert_eq!(copy.0.len(), molecule.0.len());
        assert!(copy.0.iter().all(|atom| atom.chainid == "AA"));
    }

    #[test]
    fn to_cif_string_reads_back_the_same_atoms() {
        let molecule = read_structure("data/2oob.cif.gz", &["A"]).unwrap();

        let text = molecule.to_cif_string();
        let copy = read_molecule(&text, "copy.cif", &[]).unwrap();

        assert_eq!(copy.0.len(), molecule.0.len());
        for (a, b) in molecule.0.iter().zip(&copy.0) {
            assert_eq!(
                (&a.name, &a.resname, &a.chainid, a.resseq, &a.element),
                (&b.name, &b.resname, &b.chainid, b.resseq, &b.element)
            );
            assert!((a.x - b.x).abs() < 1e-3);
            assert!((a.y - b.y).abs() < 1e-3);
            assert!((a.z - b.z).abs() < 1e-3);
            assert_eq!(a.charge, b.charge, "toppar charge for {}", a.name);
        }
    }

    #[test]
    fn write_atom_site_numbers_the_models_and_the_atoms() {
        let receptor = read_structure("data/2oob.cif.gz", &["A"]).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", &["B"]).unwrap();

        let mut out = String::new();
        data_block(&mut out, "two_models");
        write_atoms(&mut out, [&receptor.0, &ligand.0]);

        assert!(out.starts_with("data_two_models\n"));
        let rows: Vec<&str> = out.lines().filter(|l| l.starts_with("ATOM ")).collect();
        assert_eq!(rows.len(), receptor.0.len() + ligand.0.len());

        // The atom id continues in the second model.
        let first_of_model_2 = rows[receptor.0.len()];
        let fields: Vec<&str> = first_of_model_2.split_whitespace().collect();
        assert_eq!(fields[1], (receptor.0.len() + 1).to_string());
        assert_eq!(fields.last(), Some(&"2"));

        // gdock reads the first model only.
        let copy = read_molecule(&out, "two.cif", &[]).unwrap();
        assert_eq!(copy.0.len(), receptor.0.len());
    }

    #[test]
    fn the_label_items_are_derived_from_the_author_chains() {
        let receptor = read_structure("data/2oob.cif.gz", &["A"]).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", &["B"]).unwrap();
        let mut out = String::new();
        data_block(&mut out, "test");
        let model = || receptor.0.iter().chain(&ligand.0);
        write_atoms(&mut out, [model(), model()]);

        let blocks = parse(&out).unwrap();
        let atoms = blocks[0].category("atom_site").unwrap();
        let column = |name: &str| atoms.column(name).unwrap();
        let (asym, entity, seq) = (
            column("label_asym_id"),
            column("label_entity_id"),
            column("label_seq_id"),
        );
        let rows: Vec<_> = atoms.rows().collect();
        let last = receptor.0.len() + ligand.0.len() - 1;
        for (row, chain, number) in [(0, "A", "1"), (last, "B", "2"), (last + 1, "A", "1")] {
            assert_eq!(rows[row][asym], Some(chain));
            assert_eq!(rows[row][entity], Some(number));
            // `.` is read as no value.
            assert_eq!(rows[row][seq], None);
        }
    }

    #[test]
    fn write_atoms_writes_the_categories_that_atom_site_points_to() {
        let receptor = read_structure("data/2oob.cif.gz", &["A"]).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", &["B"]).unwrap();
        let mut out = String::new();
        data_block(&mut out, "test");
        write_atoms(&mut out, [&receptor.0, &ligand.0]);

        let blocks = parse(&out).unwrap();
        let rows = |category: &str| -> Vec<Vec<String>> {
            let c = blocks[0].category(category).unwrap();
            c.rows()
                .map(|r| r.iter().map(|v| v.unwrap_or("").to_string()).collect())
                .collect()
        };
        assert_eq!(rows("struct_asym"), [["A", "1"], ["B", "2"]]);
        assert_eq!(rows("entity"), [["1", "polymer"], ["2", "polymer"]]);
        let symbols: Vec<_> = rows("atom_type").concat();
        assert_eq!(symbols, ["C", "N", "O", "S"]);
        let components = rows("chem_comp");
        assert!(components.contains(&vec!["GLY".into(), "peptide linking".into()]));
        assert!(components.contains(&vec!["LEU".into(), "L-peptide linking".into()]));
    }

    #[test]
    fn write_header_names_the_entry_the_dictionary_and_gdock() {
        let mut out = String::new();
        write_header(&mut out, &PDBX);
        let block = one_block(&out);

        let value = |category: &str, item: &str| {
            let c = block.category(category).unwrap();
            c.rows().next().unwrap()[c.column(item).unwrap()].map(str::to_string)
        };
        assert_eq!(value("entry", "id").as_deref(), Some("gdock"));
        assert_eq!(
            value("audit_conform", "dict_name").as_deref(),
            Some("mmcif_pdbx.dic")
        );
        assert_eq!(value("software", "name").as_deref(), Some("gdock"));
        assert_eq!(
            value("software", "classification").as_deref(),
            Some("model building")
        );
        assert!(out.contains("'model building'"), "{out}");
    }
}
