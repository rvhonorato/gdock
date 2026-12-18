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
use std::fmt::{self, Write};

use crate::structure::{assign_parameters, element_from_name, Atom, AtomLabel, Molecule};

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
    label_asym: Option<usize>,
    label_entity: Option<usize>,
    label_seq: Option<usize>,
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
            label_asym: atoms.column("label_asym_id"),
            label_entity: atoms.column("label_entity_id"),
            label_seq: atoms.column("label_seq_id"),
        })
    }
}

/// The ATOM rows of the first model. gdock docks one pose at a time, so it
/// reads the first model only. HETATM rows (water, ligands) are not read.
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

/// Give `None` if the block has no `atom_site` category.
fn atom_rows<'t, 'a>(
    block: &'t Block<'a>,
    source: &str,
) -> Result<Option<AtomRows<'t, 'a>>, String> {
    let Some(atoms) = block.category("atom_site") else {
        return Ok(None);
    };
    let columns = AtomSiteColumns::find(atoms, source)?;
    let model = |row: &[Option<&'a str>]| columns.model.and_then(|m| row[m]);
    let first_model = atoms.rows().next().and_then(model);

    let rows = atoms
        .rows()
        .filter(|row| model(row) == first_model)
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
    atom.label = AtomLabel {
        asym_id: optional(columns.label_asym).unwrap_or("").to_string(),
        entity_id: optional(columns.label_entity).unwrap_or("").to_string(),
        seq_id: optional(columns.label_seq).and_then(|s| s.parse().ok()),
    };

    assign_parameters(&mut atom);
    Ok(atom)
}

/// Parse the text and give its first data block.
fn first_block<'a>(content: &'a str, source: &str) -> Result<Block<'a>, String> {
    let blocks = parse(content).map_err(|e| read_error(source, e))?;
    Ok(blocks
        .into_iter()
        .next()
        .expect("parse gives at least one block"))
}

/// Select the chain to read. If the caller gives no chain, and the file has
/// one chain, use that chain. In each other condition, give an error. The
/// error shows the chains of the file.
fn resolve_chain<'a>(
    chains: &'a [String],
    chain: Option<&'a str>,
    source: &str,
) -> Result<&'a str, String> {
    match chain {
        _ if chains.is_empty() => Err(format!("{source}: the file has no ATOM records")),
        Some(wanted) if chains.iter().any(|c| c == wanted) => Ok(wanted),
        Some(wanted) => Err(format!(
            "{source}: the file has no chain '{wanted}'. It has these chains: {}",
            chains.join(", ")
        )),
        None if chains.len() == 1 => Ok(&chains[0]),
        None => Err(format!(
            "{source}: the file has more than one chain ({}). Give one chain, \
             for example {source}:{}",
            chains.join(", "),
            chains[0]
        )),
    }
}

/// Read one chain of the first model from mmCIF text. The `chain` argument is
/// an `auth_asym_id` value. Give `None` if the file has one chain.
pub fn read_molecule(content: &str, source: &str, chain: Option<&str>) -> Result<Molecule, String> {
    let block = first_block(content, source)?;
    let Some(atoms) = atom_rows(&block, source)? else {
        return Err(format!("{source}: the file has no ATOM records"));
    };
    let chains = atoms.chains();
    let wanted = resolve_chain(&chains, chain, source)?;

    let mut molecule = Molecule::new();
    for (index, row) in atoms.rows.iter().enumerate() {
        if atoms.chain(row) == wanted {
            molecule
                .0
                .push(atom_from_row(&atoms.columns, row, index, source)?);
        }
    }
    Ok(molecule)
}

/// Give the chains of the mmCIF text that have ATOM records.
pub fn list_chains(content: &str, source: &str) -> Result<Vec<String>, String> {
    let block = first_block(content, source)?;
    Ok(atom_rows(&block, source)?.map_or_else(Vec::new, |atoms| atoms.chains()))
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

/// Write the atoms of each model in one `atom_site` loop. The models get the
/// numbers 1, 2, 3 and so on.
///
/// The `id` value continues across the models, because the mmCIF dictionary
/// makes each `_atom_site.id` unique in the category. gdock does not know the
/// sequence of the entity, so `label_seq_id` is `?`.
///
/// Each model is an iterator over its atoms. A docked complex can then be
/// the receptor atoms chained with the ligand atoms, with no copy.
pub fn write_atom_site<'a, M, A>(out: &mut String, models: M)
where
    M: IntoIterator<Item = A>,
    A: IntoIterator<Item = &'a Atom>,
{
    write_loop_header(out, "atom_site", &ATOM_SITE_COLUMNS);

    let mut id = 0;
    for (index, model) in models.into_iter().enumerate() {
        for atom in model {
            id += 1;
            let name = quote(&atom.name);
            let resname = quote(&atom.resname);
            let chain = text_or(&atom.chainid, "?");
            let element = text_or(&atom.element, "?");
            // An atom without a label chain (from a PDB file) keeps its
            // author chain there, so that viewers still split the chains.
            let label_asym = text_or(&atom.label.asym_id, &chain);
            let entity = text_or(&atom.label.entity_id, ".");
            let seq = atom
                .label
                .seq_id
                .map_or(Cow::Borrowed("."), |n| Cow::Owned(n.to_string()));
            let _ = writeln!(
                out,
                "ATOM {id} {element} {name} {altloc} {resname} {label_asym} {entity} {seq} \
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

/// The PDBx/mmCIF dictionary version that the `atom_site` output was checked
/// against.
const PDBX_DICT_VERSION: &str = "5.420";

/// Start a data block for a file that gdock writes. The block name is also
/// `_entry.id`. `_audit_conform` names the dictionary, and `_software`
/// names gdock.
pub fn write_header(out: &mut String, name: &str) {
    data_block(out, name);
    write_items(out, "entry", &[("id", name.into())]);
    write_items(
        out,
        "audit_conform",
        &[
            ("dict_name", "mmcif_pdbx.dic".into()),
            ("dict_version", PDBX_DICT_VERSION.into()),
            (
                "dict_location",
                "https://mmcif.wwpdb.org/dictionaries/ascii/mmcif_pdbx_v50.dic".into(),
            ),
        ],
    );
    write_items(
        out,
        "software",
        &[
            ("pdbx_ordinal", "1".into()),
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
        write_header(&mut out, "gdock");
        write_atom_site(&mut out, [&self.0]);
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
        let text = std::fs::read_to_string("data/1l2y.cif").unwrap();
        let blocks = parse(&text).unwrap();
        let atoms = blocks[0].category("atom_site").unwrap();
        let model = atoms.column("pdbx_PDB_model_num").unwrap();

        let models: std::collections::HashSet<_> = atoms.rows().map(|row| row[model]).collect();
        assert_eq!(models.len(), 38);
        assert_eq!(atoms.row_count(), 38 * 304);
    }

    #[test]
    fn the_writer_writes_each_item_that_the_reader_reads() {
        let molecule = read_structure("data/2oob.cif", Some("A")).unwrap();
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
        let mut molecule = read_structure("data/2oob.cif", Some("A")).unwrap();
        for atom in &mut molecule.0 {
            atom.chainid = "AA".to_string();
        }

        let text = molecule.to_cif_string();
        let copy = read_molecule(&text, "copy.cif", Some("AA")).unwrap();

        assert_eq!(copy.0.len(), molecule.0.len());
        assert!(copy.0.iter().all(|atom| atom.chainid == "AA"));
    }

    #[test]
    fn to_cif_string_reads_back_the_same_atoms() {
        let molecule = read_structure("data/2oob.cif", Some("A")).unwrap();

        let text = molecule.to_cif_string();
        let copy = read_molecule(&text, "copy.cif", None).unwrap();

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
        let receptor = read_structure("data/2oob.cif", Some("A")).unwrap();
        let ligand = read_structure("data/2oob.cif", Some("B")).unwrap();

        let mut out = String::new();
        data_block(&mut out, "two_models");
        write_atom_site(&mut out, [&receptor.0, &ligand.0]);

        assert!(out.starts_with("data_two_models\n"));
        let rows: Vec<&str> = out.lines().filter(|l| l.starts_with("ATOM ")).collect();
        assert_eq!(rows.len(), receptor.0.len() + ligand.0.len());

        // The atom id continues in the second model.
        let first_of_model_2 = rows[receptor.0.len()];
        let fields: Vec<&str> = first_of_model_2.split_whitespace().collect();
        assert_eq!(fields[1], (receptor.0.len() + 1).to_string());
        assert_eq!(fields.last(), Some(&"2"));

        // gdock reads the first model only.
        let copy = read_molecule(&out, "two.cif", None).unwrap();
        assert_eq!(copy.0.len(), receptor.0.len());
    }

    #[test]
    fn the_label_items_go_from_the_input_to_the_output() {
        let receptor = read_structure("data/2oob.cif", Some("A")).unwrap();
        let first = &receptor.0[0].label;
        assert_eq!(
            (
                first.asym_id.as_str(),
                first.entity_id.as_str(),
                first.seq_id
            ),
            ("A", "1", Some(8))
        );

        let text = receptor.to_cif_string();
        let block = one_block(&text);
        let atoms = block.category("atom_site").unwrap();
        let row = atoms.rows().next().unwrap();
        let item = |name: &str| row[atoms.column(name).unwrap()];
        assert_eq!(item("label_asym_id"), Some("A"));
        assert_eq!(item("label_entity_id"), Some("1"));
        assert_eq!(item("label_seq_id"), Some("8"));

        let copy = read_molecule(&text, "copy.cif", None).unwrap();
        assert_eq!(copy.0[0].label.seq_id, Some(8));
    }

    #[test]
    fn an_atom_without_labels_keeps_its_author_chain_as_the_label_chain() {
        let mut molecule = read_structure("data/2oob.cif", Some("B")).unwrap();
        molecule.0.truncate(1);
        molecule.0[0].label = AtomLabel::default();

        let text = molecule.to_cif_string();
        let block = one_block(&text);
        let atoms = block.category("atom_site").unwrap();
        let row = atoms.rows().next().unwrap();
        let item = |name: &str| row[atoms.column(name).unwrap()];
        assert_eq!(item("label_asym_id"), Some("B"));
        // `.` is read as no value.
        assert_eq!(item("label_entity_id"), None);
        assert_eq!(item("label_seq_id"), None);
        assert!(text.contains(" B . . "), "{text}");
    }

    #[test]
    fn write_header_names_the_entry_the_dictionary_and_gdock() {
        let mut out = String::new();
        write_header(&mut out, "gdock");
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
