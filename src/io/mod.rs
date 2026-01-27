mod mmcif;
mod pdb;

use anyhow::{Context, Result};
use std::fs;
use std::path::{Path, PathBuf};

use crate::model::ProteinStructure;

pub enum InputFormat {
    Mmcif,
    Pdb,
}

pub fn read_structure(path: &Path) -> Result<ProteinStructure> {
    let ext = path
        .extension()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    match ext.as_str() {
        "cif" | "mmcif" => mmcif::read_mmcif(path),
        "pdb" => pdb::read_pdb(path),
        _ => Err(anyhow::anyhow!("Unsupported file extension: {}", ext)),
    }
}

pub fn discover_inputs(input: &Path) -> Result<Vec<PathBuf>> {
    if input.is_file() {
        return Ok(vec![input.to_path_buf()]);
    }
    let mut files = Vec::new();
    if input.is_dir() {
        let mut stack = vec![input.to_path_buf()];
        while let Some(dir) = stack.pop() {
            for entry in fs::read_dir(&dir).with_context(|| format!("read_dir {:?}", dir))? {
                let entry = entry?;
                let path = entry.path();
                if path.is_dir() {
                    stack.push(path);
                } else if let Some(ext) = path.extension().and_then(|s| s.to_str()) {
                    let ext = ext.to_ascii_lowercase();
                    if ext == "cif" || ext == "mmcif" || ext == "pdb" {
                        files.push(path);
                    }
                }
            }
        }
    }
    files.sort();
    Ok(files)
}
