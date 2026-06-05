//! Shared fixtures for integration tests.
//!
//! `tests/<name>.rs` files are each compiled as a separate crate; including
//! this via `mod common;` shares the helpers without re-emitting them.

use kira_protein_longevity_analysis::model::{
    AminoAcid, Chain, NormalizedProtein, ProteinStructure, Residue, ResidueRef, SoaPositions, Vec3,
};

/// Linear chain of `len` alanines along the x-axis.
pub fn linear_alanine(len: usize) -> NormalizedProtein {
    let mut residues = Vec::with_capacity(len);
    let mut positions = Vec::with_capacity(len);
    let mut positions_ca = Vec::with_capacity(len);
    let mut residue_refs = Vec::with_capacity(len);
    let mut aa_seq = Vec::with_capacity(len);

    for i in 0..len {
        let ca = Vec3::new(i as f32, 0.0, 0.0);
        let cb = Vec3::new(i as f32 + 0.5, 0.0, 0.0);
        residues.push(Residue {
            idx: i as i32 + 1,
            aa: AminoAcid::Ala,
            atom_ca: ca,
            atom_cb: Some(cb),
            atom_n: None,
            atom_c: None,
            is_missing: false,
        });
        positions.push(cb);
        positions_ca.push(ca);
        residue_refs.push(ResidueRef {
            chain_index: 0,
            residue_index: i as u32,
        });
        aa_seq.push(AminoAcid::Ala);
    }

    let structure = ProteinStructure {
        id: "mono".to_string(),
        chains: vec![Chain {
            id: "A".to_string(),
            residues,
        }],
    };
    let soa = SoaPositions::from_points(&positions);

    NormalizedProtein {
        structure,
        positions,
        positions_ca,
        residue_refs,
        aa_seq,
        chain_offsets: vec![0, len as u32],
        soa,
    }
}

/// Lys + Asp pair at 4 Å along the x-axis (a salt-bridge geometry).
pub fn lys_asp_pair() -> NormalizedProtein {
    let residues = vec![
        Residue {
            idx: 1,
            aa: AminoAcid::Lys,
            atom_ca: Vec3::ZERO,
            atom_cb: Some(Vec3::new(1.5, 0.0, 0.0)),
            atom_n: None,
            atom_c: None,
            is_missing: false,
        },
        Residue {
            idx: 2,
            aa: AminoAcid::Asp,
            atom_ca: Vec3::new(4.0, 0.0, 0.0),
            atom_cb: Some(Vec3::new(5.5, 0.0, 0.0)),
            atom_n: None,
            atom_c: None,
            is_missing: false,
        },
    ];
    let structure = ProteinStructure {
        id: "pair".to_string(),
        chains: vec![Chain {
            id: "A".to_string(),
            residues,
        }],
    };
    let positions = vec![Vec3::new(1.5, 0.0, 0.0), Vec3::new(5.5, 0.0, 0.0)];
    let soa = SoaPositions::from_points(&positions);

    NormalizedProtein {
        structure,
        positions: positions.clone(),
        positions_ca: positions,
        residue_refs: vec![
            ResidueRef {
                chain_index: 0,
                residue_index: 0,
            },
            ResidueRef {
                chain_index: 0,
                residue_index: 1,
            },
        ],
        aa_seq: vec![AminoAcid::Lys, AminoAcid::Asp],
        chain_offsets: vec![0, 2],
        soa,
    }
}
