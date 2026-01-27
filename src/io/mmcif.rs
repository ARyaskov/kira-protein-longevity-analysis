use anyhow::{Context, Result};
use kira_mmcif::{AtomName, ChainId, ResidueName, Structure, read_structure};
use std::path::Path;

use crate::model::{AminoAcid, Chain, ProteinStructure, Residue, Vec3};

pub fn read_mmcif(path: &Path) -> Result<ProteinStructure> {
    let structure = match read_structure(path) {
        Ok(structure) => structure,
        Err(err) => {
            let err_text = format!("{err:?}");
            if err_text.contains("unterminated semicolon text")
                || err_text.contains("invalid chain id")
            {
                let filtered = filter_atom_site_only(path)?;
                read_structure(&filtered)
                    .with_context(|| format!("read filtered mmcif {:?}", filtered))?
            } else {
                return Err(err).with_context(|| format!("read mmcif {:?}", path));
            }
        }
    };
    let model = structure
        .models
        .get(0)
        .ok_or_else(|| anyhow::anyhow!("mmCIF structure has no models"))?;

    let mut chains = Vec::new();
    for chain in &model.chains {
        let chain_id = chain_id_to_string(chain.id);
        let mut residues = Vec::new();
        for residue in &chain.residues {
            let mut ca = None;
            let mut n = None;
            let mut c = None;

            for atom in &residue.atoms {
                match atom.name {
                    AtomName::N => {
                        n = Some(Vec3 {
                            x: atom.x,
                            y: atom.y,
                            z: atom.z,
                        })
                    }
                    AtomName::CA => {
                        ca = Some(Vec3 {
                            x: atom.x,
                            y: atom.y,
                            z: atom.z,
                        })
                    }
                    AtomName::C => {
                        c = Some(Vec3 {
                            x: atom.x,
                            y: atom.y,
                            z: atom.z,
                        })
                    }
                    AtomName::O => {
                        let _ = atom;
                    }
                }
            }

            let aa = residue_name_to_aa(residue.name);
            let atom_ca = ca.unwrap_or(Vec3::default());
            residues.push(Residue {
                idx: residue.seq_id,
                aa,
                atom_ca,
                atom_cb: None,
                atom_n: n,
                atom_c: c,
                is_missing: ca.is_none(),
            });
        }
        chains.push(Chain {
            id: chain_id,
            residues,
        });
    }

    let entry_id = path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("unknown")
        .to_string();

    Ok(ProteinStructure {
        id: entry_id,
        chains,
    })
}

fn residue_name_to_aa(name: ResidueName) -> AminoAcid {
    match name {
        ResidueName::ALA => AminoAcid::Ala,
        ResidueName::ARG => AminoAcid::Arg,
        ResidueName::ASN => AminoAcid::Asn,
        ResidueName::ASP => AminoAcid::Asp,
        ResidueName::CYS => AminoAcid::Cys,
        ResidueName::GLN => AminoAcid::Gln,
        ResidueName::GLU => AminoAcid::Glu,
        ResidueName::GLY => AminoAcid::Gly,
        ResidueName::HIS => AminoAcid::His,
        ResidueName::ILE => AminoAcid::Ile,
        ResidueName::LEU => AminoAcid::Leu,
        ResidueName::LYS => AminoAcid::Lys,
        ResidueName::MET => AminoAcid::Met,
        ResidueName::PHE => AminoAcid::Phe,
        ResidueName::PRO => AminoAcid::Pro,
        ResidueName::SER => AminoAcid::Ser,
        ResidueName::THR => AminoAcid::Thr,
        ResidueName::TRP => AminoAcid::Trp,
        ResidueName::TYR => AminoAcid::Tyr,
        ResidueName::VAL => AminoAcid::Val,
        ResidueName::UNK => AminoAcid::Unknown,
    }
}

fn chain_id_to_string(chain_id: ChainId) -> String {
    let idx = chain_id.as_u8();
    let ch = if idx < 26 { (b'A' + idx) as char } else { 'A' };
    ch.to_string()
}

fn filter_atom_site_only(path: &Path) -> Result<std::path::PathBuf> {
    use std::fs::File;
    use std::io::{BufRead, BufReader, Write};

    let file = File::open(path).with_context(|| format!("open mmcif {:?} for filtering", path))?;
    let reader = BufReader::new(file);

    let mut output = String::new();
    let mut in_semicolon = false;
    let mut in_atom_site = false;
    let mut saw_headers = false;
    let mut atom_headers: Vec<String> = Vec::new();
    let mut label_asym_idx: Option<usize> = None;
    let mut chain_map: std::collections::HashMap<String, String> = std::collections::HashMap::new();
    let mut chain_pool = build_chain_pool();

    for line in reader.lines() {
        let line = line?;
        let trimmed = line.trim();

        if trimmed.starts_with("data_") {
            if !output.contains("data_") {
                output.push_str(&line);
                output.push('\n');
            }
            in_atom_site = false;
            saw_headers = false;
            continue;
        }

        if trimmed.starts_with(';') {
            in_semicolon = !in_semicolon;
            continue;
        }
        if in_semicolon {
            continue;
        }

        if trimmed == "loop_" {
            in_atom_site = false;
            saw_headers = false;
            atom_headers.clear();
            label_asym_idx = None;
            continue;
        }

        if trimmed.starts_with("_atom_site.") {
            if !saw_headers {
                output.push_str("loop_\n");
                saw_headers = true;
            }
            in_atom_site = true;
            atom_headers.push(trimmed.to_string());
            if trimmed == "_atom_site.label_asym_id" {
                label_asym_idx = Some(atom_headers.len() - 1);
            }
            output.push_str(&line);
            output.push('\n');
            continue;
        }

        if trimmed.starts_with('_') {
            in_atom_site = false;
            continue;
        }

        if in_atom_site && !trimmed.is_empty() {
            let tokens = tokenize_cif_line(&line);
            if let Some(idx) = label_asym_idx {
                if tokens.len() == atom_headers.len() && idx < tokens.len() {
                    let original = tokens[idx].clone();
                    let mapped = chain_map
                        .entry(original.clone())
                        .or_insert_with(|| chain_pool.next().unwrap_or_else(|| "A".to_string()))
                        .clone();
                    let mut rebuilt = tokens;
                    rebuilt[idx] = mapped;
                    output.push_str(&rebuilt.join(" "));
                    output.push('\n');
                    continue;
                }
            }
            output.push_str(&line);
            output.push('\n');
        }
    }

    if output.trim().is_empty() {
        return Err(anyhow::anyhow!("no _atom_site loop found in mmcif"));
    }

    let mut temp = std::env::temp_dir();
    temp.push(format!("kira_atom_site_{}.cif", unique_suffix(path)));
    let mut out = File::create(&temp).with_context(|| format!("create temp mmcif {:?}", temp))?;
    out.write_all(output.as_bytes())
        .with_context(|| format!("write temp mmcif {:?}", temp))?;
    Ok(temp)
}

fn tokenize_cif_line(line: &str) -> Vec<String> {
    let mut tokens = Vec::new();
    let mut chars = line.chars().peekable();
    while let Some(&ch) = chars.peek() {
        if ch.is_whitespace() {
            chars.next();
            continue;
        }
        if ch == '\'' || ch == '"' {
            let quote = ch;
            chars.next();
            let mut buf = String::new();
            while let Some(c) = chars.next() {
                if c == quote {
                    break;
                }
                buf.push(c);
            }
            tokens.push(buf);
        } else {
            let mut buf = String::new();
            while let Some(&c) = chars.peek() {
                if c.is_whitespace() {
                    break;
                }
                buf.push(c);
                chars.next();
            }
            tokens.push(buf);
        }
    }
    tokens
}

fn build_chain_pool() -> impl Iterator<Item = String> {
    let mut ids = Vec::new();
    for c in b'A'..=b'Z' {
        ids.push((c as char).to_string());
    }
    for c in b'a'..=b'z' {
        ids.push((c as char).to_string());
    }
    ids.into_iter()
}

fn unique_suffix(path: &Path) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut hasher = std::collections::hash_map::DefaultHasher::new();
    path.to_string_lossy().hash(&mut hasher);
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos() as u64 ^ hasher.finish())
        .unwrap_or_else(|_| hasher.finish())
}
