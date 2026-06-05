use crate::model::{
    ContactFeatures, NormalizedProtein, StrainFeatures, constants, normalize_or_self,
};
use crate::pipeline::clamp01;

pub fn run(protein: &NormalizedProtein, contacts: &ContactFeatures) -> StrainFeatures {
    let n = protein.positions_ca.len();
    let mut strain_local = vec![0.0f32; n];
    let mut strain_sum = 0.0f32;
    let mut contributing = 0usize;

    let inv_window = 1.0 / (constants::TURN_T1 - constants::TURN_T0);

    for (start, end) in protein.chain_ranges() {
        if end < start + 3 {
            continue;
        }
        #[allow(clippy::needless_range_loop)] // sliding window of three Cα atoms
        for i in (start + 1)..(end - 1) {
            let prev = protein.positions_ca[i - 1];
            let curr = protein.positions_ca[i];
            let next = protein.positions_ca[i + 1];
            let u = normalize_or_self(curr - prev);
            let v = normalize_or_self(next - curr);
            let dot = u.dot(v).clamp(-1.0, 1.0);
            let angle = dot.acos();
            let strain = clamp01((angle - constants::TURN_T0) * inv_window);
            strain_local[i] = strain;
            strain_sum += strain;
            contributing += 1;
        }
    }

    let loop_penalty = loop_penalty(contacts);
    let base = if contributing > 0 {
        strain_sum / contributing as f32
    } else {
        0.0
    };
    let strain_index = clamp01(base + loop_penalty);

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
                penalty += current as f32 * 0.01;
            }
            current = 0;
        }
    }
    if current >= constants::LOOP_LEN_PENALTY {
        penalty += current as f32 * 0.01;
    }
    penalty.min(0.2)
}
