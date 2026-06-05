use anyhow::{Context, Result};
use kira_mmcif::{AtomName, ResidueName, read_structure};
use std::path::Path;

use crate::model::{AminoAcid, Chain, ProteinStructure, Residue, Vec3};

pub fn read_mmcif(path: &Path) -> Result<ProteinStructure> {
    let structure = read_structure(path).with_context(|| format!("read mmcif {path:?}"))?;

    let Some(model) = structure.models.first() else {
        anyhow::bail!("mmCIF structure has no models");
    };

    let mut chains = Vec::with_capacity(model.chains.len());
    for chain in &model.chains {
        let chain_id = chain.id.as_str().to_string();
        let mut residues = Vec::with_capacity(chain.residues.len());

        for residue in &chain.residues {
            let mut ca: Option<Vec3> = None;
            let mut n: Option<Vec3> = None;
            let mut c: Option<Vec3> = None;

            for atom in &residue.atoms {
                let p = Vec3::new(atom.x, atom.y, atom.z);
                match atom.name {
                    AtomName::N => n = Some(p),
                    AtomName::CA => ca = Some(p),
                    AtomName::C => c = Some(p),
                    AtomName::O => {}
                }
            }

            let aa = residue_name_to_aa(residue.name);
            // `.` (missing seq_id) → 0, matching the PDB-side convention.
            let idx = residue.seq_id.unwrap_or(0);
            let atom_ca = ca.unwrap_or_default();
            residues.push(Residue {
                idx,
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

#[inline]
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
