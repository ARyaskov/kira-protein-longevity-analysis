use crate::model::{ContactFeatures, ExposureFeatures, NormalizedProtein, constants};
use crate::pipeline::clamp01;

pub fn run(protein: &NormalizedProtein, contacts: &ContactFeatures) -> ExposureFeatures {
    let mut exposure_estimate = Vec::with_capacity(contacts.neighbor_count_large.len());
    let mut exposed_hydrophobe = Vec::with_capacity(contacts.neighbor_count_large.len());
    let mut local_packing_score = Vec::with_capacity(contacts.local_contact_count.len());

    let mut buried_sum = 0.0f32;
    let mut buried_count = 0usize;
    let mut exposed_hydrophobic_count = 0usize;

    for (idx, &count) in contacts.neighbor_count_large.iter().enumerate() {
        let exposure = 1.0 - clamp01(count as f32 / constants::NEIGHBOR_NORM);
        exposure_estimate.push(exposure);
        let residue = &protein.structure.chains[protein.residue_refs[idx].chain_index].residues
            [protein.residue_refs[idx].residue_index];
        let is_exposed_hydro =
            exposure > constants::EXPOSED_THRESHOLD && residue.aa.is_hydrophobic();
        exposed_hydrophobe.push(is_exposed_hydro);
        if is_exposed_hydro {
            exposed_hydrophobic_count += 1;
        }
        let packing =
            1.0 - (-constants::PACKING_K * contacts.local_contact_count[idx] as f32).exp();
        local_packing_score.push(packing);
        if exposure < constants::BURIED_THRESHOLD {
            buried_sum += packing;
            buried_count += 1;
        }
    }

    let core_packing = if buried_count > 0 {
        buried_sum / buried_count as f32
    } else if !local_packing_score.is_empty() {
        local_packing_score.iter().sum::<f32>() / local_packing_score.len() as f32
    } else {
        0.0
    };

    let exposed_hydrophobic_load = if exposed_hydrophobe.is_empty() {
        0.0
    } else {
        exposed_hydrophobic_count as f32 / exposed_hydrophobe.len() as f32
    };

    ExposureFeatures {
        exposure_estimate,
        exposed_hydrophobe,
        local_packing_score,
        core_packing,
        exposed_hydrophobic_load,
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{
        AminoAcid, Chain, ContactFeatures, NormalizedProtein, ProteinStructure, Residue,
        ResidueRef, SoaPositions, Vec3,
    };

    fn build_protein(len: usize) -> NormalizedProtein {
        let mut residues = Vec::new();
        let mut positions = Vec::new();
        let mut residue_refs = Vec::new();
        for i in 0..len {
            residues.push(Residue {
                idx: i as i32 + 1,
                aa: AminoAcid::Ala,
                atom_ca: Vec3 {
                    x: i as f32,
                    y: 0.0,
                    z: 0.0,
                },
                atom_cb: Some(Vec3 {
                    x: i as f32 + 0.5,
                    y: 0.0,
                    z: 0.0,
                }),
                atom_n: None,
                atom_c: None,
                is_missing: false,
            });
            positions.push(Vec3 {
                x: i as f32 + 0.5,
                y: 0.0,
                z: 0.0,
            });
            residue_refs.push(ResidueRef {
                chain_index: 0,
                residue_index: i,
            });
        }
        let chain = Chain {
            id: "A".to_string(),
            residues,
        };
        let structure = ProteinStructure {
            id: "mono".to_string(),
            chains: vec![chain],
        };
        NormalizedProtein {
            structure,
            positions: positions.clone(),
            positions_ca: positions.clone(),
            residue_refs,
            chain_offsets: vec![0],
            soa: SoaPositions::new(&positions),
        }
    }

    #[test]
    fn test_exposure_monotonicity() {
        let protein = build_protein(3);
        let contacts = ContactFeatures {
            local_contact_count: vec![0, 0, 0],
            neighbor_count_large: vec![1, 5, 10],
        };
        let exposure = run(&protein, &contacts);
        assert!(exposure.exposure_estimate[0] > exposure.exposure_estimate[1]);
        assert!(exposure.exposure_estimate[1] > exposure.exposure_estimate[2]);
    }
}
