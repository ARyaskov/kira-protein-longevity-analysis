use crate::model::{NormalizedProtein, ProteinStructure, ResidueRef, SoaPositions, Vec3};

pub fn run(structure: ProteinStructure) -> NormalizedProtein {
    let mut positions = Vec::new();
    let mut positions_ca = Vec::new();
    let mut residue_refs = Vec::new();
    let mut chain_offsets = Vec::new();

    let mut index = 0usize;
    for (chain_index, chain) in structure.chains.iter().enumerate() {
        chain_offsets.push(index);
        for (residue_index, residue) in chain.residues.iter().enumerate() {
            let ca = residue.atom_ca;
            let cb = residue
                .atom_cb
                .unwrap_or_else(|| virtual_cb(residue.atom_n, residue.atom_ca, residue.atom_c));
            positions.push(cb);
            positions_ca.push(ca);
            residue_refs.push(ResidueRef {
                chain_index,
                residue_index,
            });
            index += 1;
        }
    }

    let soa = SoaPositions::new(&positions);

    NormalizedProtein {
        structure,
        positions,
        positions_ca,
        residue_refs,
        chain_offsets,
        soa,
    }
}

fn virtual_cb(n: Option<Vec3>, ca: Vec3, c: Option<Vec3>) -> Vec3 {
    if let (Some(n), Some(c)) = (n, c) {
        let b = normalize(n.sub(ca));
        let cvec = normalize(ca.sub(c));
        let a = normalize(b.add(cvec));
        ca.add(a.scale(1.5))
    } else {
        ca
    }
}

fn normalize(v: Vec3) -> Vec3 {
    let norm = v.norm();
    if norm > 0.0 { v.scale(1.0 / norm) } else { v }
}
