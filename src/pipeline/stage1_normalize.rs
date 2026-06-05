use crate::model::{
    NormalizedProtein, ProteinStructure, ResidueRef, SoaPositions, Vec3, normalize_or_self,
};

pub fn run(structure: ProteinStructure) -> NormalizedProtein {
    let total: usize = structure.chains.iter().map(|c| c.residues.len()).sum();

    let mut positions = Vec::with_capacity(total);
    let mut positions_ca = Vec::with_capacity(total);
    let mut residue_refs = Vec::with_capacity(total);
    let mut aa_seq = Vec::with_capacity(total);
    // chains.len()+1 entries with trailing total → half-open ranges via windows(2).
    let mut chain_offsets = Vec::with_capacity(structure.chains.len() + 1);

    let mut index = 0u32;
    for (chain_index, chain) in structure.chains.iter().enumerate() {
        chain_offsets.push(index);
        for (residue_index, residue) in chain.residues.iter().enumerate() {
            let ca = residue.atom_ca;
            let cb = residue
                .atom_cb
                .unwrap_or_else(|| virtual_cb(residue.atom_n, residue.atom_ca, residue.atom_c));
            positions.push(cb);
            positions_ca.push(ca);
            aa_seq.push(residue.aa);
            residue_refs.push(ResidueRef {
                chain_index: chain_index as u32,
                residue_index: residue_index as u32,
            });
            index += 1;
        }
    }
    chain_offsets.push(index);

    let soa = SoaPositions::from_points(&positions);

    NormalizedProtein {
        structure,
        positions,
        positions_ca,
        residue_refs,
        aa_seq,
        chain_offsets,
        soa,
    }
}

#[inline]
fn virtual_cb(n: Option<Vec3>, ca: Vec3, c: Option<Vec3>) -> Vec3 {
    if let (Some(n), Some(c)) = (n, c) {
        let b = normalize_or_self(n - ca);
        let cvec = normalize_or_self(ca - c);
        let a = normalize_or_self(b + cvec);
        ca + a * 1.5
    } else {
        ca
    }
}
