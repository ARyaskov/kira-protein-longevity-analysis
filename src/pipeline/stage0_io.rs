use anyhow::{Context, Result};
use std::path::Path;

use crate::io::{discover_inputs, read_structure};
use crate::model::ProteinStructure;

pub fn load_structures(input: &Path) -> Result<Vec<ProteinStructure>> {
    let files = discover_inputs(input)?;
    let mut proteins = Vec::new();
    for path in files {
        let structure =
            read_structure(&path).with_context(|| format!("parse structure {:?}", path))?;
        proteins.push(structure);
    }
    Ok(proteins)
}
