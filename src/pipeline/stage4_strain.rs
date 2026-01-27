use crate::model::{ContactFeatures, NormalizedProtein, StrainFeatures, constants};
use crate::pipeline::clamp01;

pub fn run(protein: &NormalizedProtein, contacts: &ContactFeatures) -> StrainFeatures {
    let mut strain_local = vec![0.0f32; protein.positions_ca.len()];
    let mut strain_sum = 0.0f32;

    for (chain_idx, chain) in protein.structure.chains.iter().enumerate() {
        let start = protein.chain_offsets[chain_idx];
        let end = start + chain.residues.len();
        for i in (start + 1)..end.saturating_sub(1) {
            let prev = protein.positions_ca[i - 1];
            let curr = protein.positions_ca[i];
            let next = protein.positions_ca[i + 1];
            let u = normalize(curr.sub(prev));
            let v = normalize(next.sub(curr));
            let dot = (u.dot(v)).clamp(-1.0, 1.0);
            let angle = dot.acos();
            let strain =
                clamp01((angle - constants::TURN_T0) / (constants::TURN_T1 - constants::TURN_T0));
            strain_local[i] = strain;
            strain_sum += strain;
        }
    }

    let loop_penalty = loop_penalty(contacts);
    let mut strain_index = if !strain_local.is_empty() {
        strain_sum / strain_local.len() as f32
    } else {
        0.0
    };
    strain_index = clamp01(strain_index + loop_penalty);

    StrainFeatures {
        strain_local,
        strain_index,
    }
}

fn loop_penalty(contacts: &ContactFeatures) -> f32 {
    let mut penalty = 0.0f32;
    let mut current = 0usize;
    for &count in &contacts.local_contact_count {
        if count < constants::CONTACT_LOW {
            current += 1;
        } else {
            if current >= constants::LOOP_LEN_PENALTY {
                penalty += (current as f32) * 0.01;
            }
            current = 0;
        }
    }
    if current >= constants::LOOP_LEN_PENALTY {
        penalty += (current as f32) * 0.01;
    }
    penalty.min(0.2)
}

fn normalize(v: crate::model::Vec3) -> crate::model::Vec3 {
    let norm = v.norm();
    if norm > 0.0 { v.scale(1.0 / norm) } else { v }
}
