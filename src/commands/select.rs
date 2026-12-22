//! The `select` command: pick the output decoys from a run file.

use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};

use super::or_exit;
use crate::output;
use crate::record::Record;
use crate::reporting;
use crate::select::{select, Selection};

pub struct SelectConfig {
    /// The run file, `.cif` or `.cif.gz`.
    pub input: String,
    /// What the file holds. The caller reads it first, because the defaults
    /// of the selection come from it.
    pub record: Record,
    pub selection: Selection,
    pub output_dir: Option<String>,
}

pub fn run(config: SelectConfig) {
    let SelectConfig {
        input,
        record,
        selection,
        output_dir,
    } = config;

    reporting::selection_header(&input, &record, &selection);

    let decoys = select(&record, &selection);
    if decoys.is_empty() {
        eprintln!("Error: {input}: the selection gives no decoy");
        std::process::exit(1);
    }
    reporting::model_table(&decoys, true, output::FIRST_MODEL_OF_A_SELECTION);

    let individuals = crate::select::individuals_of(&record, &decoys);
    let text = output::to_models_cif(&record, &input, &selection, &decoys, &individuals);
    let out_dir = match &output_dir {
        Some(dir) => {
            let path = PathBuf::from(dir);
            or_exit(
                fs::create_dir_all(&path)
                    .map_err(|e| format!("cannot make the directory '{dir}': {e}")),
            );
            path
        }
        None => PathBuf::from("."),
    };
    let path = out_dir.join("models.cif");
    or_exit(fs::write(&path, text).map_err(|e| format!("cannot write '{}': {e}", path.display())));
    reporting::selection_summary(decoys.len(), &path);
}

/// Read a `.cif` or a `.cif.gz` file as text.
pub fn read_text(path: &str) -> Result<String, String> {
    let file = fs::File::open(path).map_err(|e| format!("cannot open '{path}': {e}"))?;
    let mut reader: Box<dyn Read> = if Path::new(path).extension().is_some_and(|e| e == "gz") {
        Box::new(flate2::read::GzDecoder::new(file))
    } else {
        Box::new(file)
    };
    let mut content = String::new();
    reader
        .read_to_string(&mut content)
        .map_err(|e| format!("cannot read '{path}': {e}"))?;
    Ok(content)
}
