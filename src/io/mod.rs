mod mmcif;
mod pdb;

use anyhow::{Context, Result};
use std::fs;
use std::path::{Path, PathBuf};

use crate::model::ProteinStructure;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InputFormat {
    Mmcif,
    Pdb,
}

impl InputFormat {
    pub fn from_path(path: &Path) -> Option<Self> {
        let ext = path.extension()?.to_str()?.to_ascii_lowercase();
        match ext.as_str() {
            "cif" | "mmcif" => Some(Self::Mmcif),
            "pdb" => Some(Self::Pdb),
            _ => None,
        }
    }
}

pub fn read_structure(path: &Path) -> Result<ProteinStructure> {
    match InputFormat::from_path(path) {
        Some(InputFormat::Mmcif) => mmcif::read_mmcif(path),
        Some(InputFormat::Pdb) => pdb::read_pdb(path),
        None => Err(anyhow::anyhow!("Unsupported file extension: {:?}", path)),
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
                } else if InputFormat::from_path(&path).is_some() {
                    files.push(path);
                }
            }
        }
    }
    files.sort();
    Ok(files)
}
