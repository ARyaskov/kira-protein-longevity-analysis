use anyhow::{Context, Result};
use rayon::prelude::*;
use std::path::Path;

use crate::io::{discover_inputs, read_structure};
use crate::model::ProteinStructure;

pub fn load_structures(input: &Path) -> Result<Vec<ProteinStructure>> {
    let files = discover_inputs(input)?;
    files
        .par_iter()
        .map(|path| read_structure(path).with_context(|| format!("parse structure {path:?}")))
        .collect()
}
