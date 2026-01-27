use anyhow::{Context, Result};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use crate::model::{AminoAcid, Chain, ProteinStructure, Residue, Vec3};

pub fn read_pdb(path: &Path) -> Result<ProteinStructure> {
    let file = File::open(path).with_context(|| format!("open pdb {:?}", path))?;
    let reader = BufReader::new(file);

    let entry_id = path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("unknown")
        .to_string();

    let mut residue_map: BTreeMap<(String, i32), ResidueBuilder> = BTreeMap::new();

    for line in reader.lines() {
        let line = line?;
        if !line.starts_with("ATOM") && !line.starts_with("HETATM") {
            continue;
        }
        let atom_name = line.get(12..16).unwrap_or("").trim();
        let res_name = line.get(17..20).unwrap_or("").trim();
        let chain_id = line.get(21..22).unwrap_or("A").trim();
        let res_seq = line.get(22..26).unwrap_or("").trim();
        let x = line.get(30..38).unwrap_or("").trim();
        let y = line.get(38..46).unwrap_or("").trim();
        let z = line.get(46..54).unwrap_or("").trim();
        let seq_id = res_seq.parse::<i32>().unwrap_or(0);
        let pos = Vec3 {
            x: x.parse::<f32>().unwrap_or(0.0),
            y: y.parse::<f32>().unwrap_or(0.0),
            z: z.parse::<f32>().unwrap_or(0.0),
        };
        let key = (chain_id.to_string(), seq_id);
        let builder = residue_map
            .entry(key)
            .or_insert_with(|| ResidueBuilder::new(seq_id, res_name));
        builder.insert_atom(atom_name, pos);
    }

    let mut chains_map: BTreeMap<String, Vec<Residue>> = BTreeMap::new();
    for ((chain_id, _), builder) in residue_map {
        let residue = builder.build();
        chains_map.entry(chain_id).or_default().push(residue);
    }
    let mut chains = Vec::new();
    for (chain_id, mut residues) in chains_map {
        residues.sort_by_key(|r| r.idx);
        chains.push(Chain {
            id: chain_id,
            residues,
        });
    }

    Ok(ProteinStructure {
        id: entry_id,
        chains,
    })
}

struct ResidueBuilder {
    idx: i32,
    aa: AminoAcid,
    ca: Option<Vec3>,
    cb: Option<Vec3>,
    n: Option<Vec3>,
    c: Option<Vec3>,
}

impl ResidueBuilder {
    fn new(idx: i32, res_name: &str) -> Self {
        Self {
            idx,
            aa: AminoAcid::from_3letter(res_name),
            ca: None,
            cb: None,
            n: None,
            c: None,
        }
    }

    fn insert_atom(&mut self, atom_name: &str, pos: Vec3) {
        match atom_name.trim() {
            "CA" => self.ca = Some(pos),
            "CB" => self.cb = Some(pos),
            "N" => self.n = Some(pos),
            "C" => self.c = Some(pos),
            _ => {}
        }
    }

    fn build(self) -> Residue {
        Residue {
            idx: self.idx,
            aa: self.aa,
            atom_ca: self.ca.unwrap_or(Vec3::default()),
            atom_cb: self.cb,
            atom_n: self.n,
            atom_c: self.c,
            is_missing: self.ca.is_none(),
        }
    }
}
