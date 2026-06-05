use crate::model::{ContactFeatures, ExposureFeatures, NormalizedProtein, constants};
use crate::pipeline::clamp01;

pub fn run(protein: &NormalizedProtein, contacts: &ContactFeatures) -> ExposureFeatures {
    let n = contacts.neighbor_count_large.len();
    let mut exposure_estimate = Vec::with_capacity(n);
    let mut exposed_hydrophobe = Vec::with_capacity(n);
    let mut local_packing_score = Vec::with_capacity(n);

    let mut buried_sum = 0.0f32;
    let mut buried_count = 0usize;
    let mut exposed_hydrophobic_count = 0usize;

    let neighbor_norm_inv = 1.0 / constants::NEIGHBOR_NORM;

    for (i, &count_large) in contacts.neighbor_count_large.iter().enumerate() {
        let exposure = 1.0 - clamp01(count_large as f32 * neighbor_norm_inv);
        exposure_estimate.push(exposure);

        let aa = protein.aa_seq[i];
        let is_exposed_hydro = exposure > constants::EXPOSED_THRESHOLD && aa.is_hydrophobic();
        exposed_hydrophobe.push(is_exposed_hydro);
        if is_exposed_hydro {
            exposed_hydrophobic_count += 1;
        }

        let packing = 1.0 - (-constants::PACKING_K * contacts.local_contact_count[i] as f32).exp();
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
