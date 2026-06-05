use anyhow::{Context, Result};
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use crate::model::{AminoAcid, Chain, ProteinStructure, Residue, Vec3};

pub fn read_pdb(path: &Path) -> Result<ProteinStructure> {
    let file = File::open(path).with_context(|| format!("open pdb {path:?}"))?;
    let reader = BufReader::with_capacity(64 * 1024, file);

    let entry_id = path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("unknown")
        .to_string();

    let mut chains_index: FxHashMap<String, usize> = FxHashMap::default();
    let mut chains: Vec<(String, Vec<Residue>)> = Vec::new();
    let mut last_key: Option<(usize, i32)> = None;
    let mut parse_failures = 0usize;

    for (lineno, line) in reader.lines().enumerate() {
        let line = line?;
        if !(line.starts_with("ATOM") || line.starts_with("HETATM")) {
            continue;
        }
        let atom_name = line.get(12..16).unwrap_or("").trim();
        let res_name = line.get(17..20).unwrap_or("").trim();
        let chain_id = line.get(21..22).unwrap_or("A").trim();
        let chain_id = if chain_id.is_empty() { "A" } else { chain_id };
        let res_seq_raw = line.get(22..26).unwrap_or("").trim();
        let Some(seq_id) = res_seq_raw.parse::<i32>().ok() else {
            parse_failures += 1;
            continue;
        };
        let Some(pos) = parse_vec3_fields(&line) else {
            parse_failures += 1;
            eprintln!(
                "warning: malformed coordinates at {}:{}",
                path.display(),
                lineno + 1
            );
            continue;
        };

        let chain_idx = match chains_index.get(chain_id) {
            Some(&i) => i,
            None => {
                let i = chains.len();
                chains_index.insert(chain_id.to_string(), i);
                chains.push((chain_id.to_string(), Vec::new()));
                i
            }
        };

        let residues = &mut chains[chain_idx].1;
        let needs_new = match last_key {
            Some((c, s)) => c != chain_idx || s != seq_id,
            None => true,
        };
        if needs_new {
            let existing = residues.iter_mut().find(|r| r.idx == seq_id);
            if existing.is_none() {
                residues.push(Residue {
                    idx: seq_id,
                    aa: AminoAcid::from_3letter(res_name),
                    atom_ca: Vec3::ZERO,
                    atom_cb: None,
                    atom_n: None,
                    atom_c: None,
                    is_missing: true,
                });
            }
            last_key = Some((chain_idx, seq_id));
        }

        let residue = residues
            .iter_mut()
            .rfind(|r| r.idx == seq_id)
            .expect("residue just inserted");
        insert_atom(residue, atom_name, pos);
    }

    if parse_failures > 0 {
        eprintln!(
            "warning: {} malformed atom records skipped in {}",
            parse_failures,
            path.display()
        );
    }

    let mut chains_out = Vec::with_capacity(chains.len());
    for (id, mut residues) in chains {
        residues.sort_by_key(|r| r.idx);
        chains_out.push(Chain { id, residues });
    }

    Ok(ProteinStructure {
        id: entry_id,
        chains: chains_out,
    })
}

#[inline]
fn insert_atom(residue: &mut Residue, atom_name: &str, pos: Vec3) {
    match atom_name {
        "CA" => {
            residue.atom_ca = pos;
            residue.is_missing = false;
        }
        "CB" => residue.atom_cb = Some(pos),
        "N" => residue.atom_n = Some(pos),
        "C" => residue.atom_c = Some(pos),
        _ => {}
    }
}

fn parse_vec3_fields(line: &str) -> Option<Vec3> {
    let x = line.get(30..38)?.trim().parse::<f32>().ok()?;
    let y = line.get(38..46)?.trim().parse::<f32>().ok()?;
    let z = line.get(46..54)?.trim().parse::<f32>().ok()?;
    Some(Vec3::new(x, y, z))
}
