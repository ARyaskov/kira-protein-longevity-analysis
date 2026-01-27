use crate::model::{ExposureFeatures, NormalizedProtein, RosFeatures, RosLevel, constants};

pub fn run(protein: &NormalizedProtein, exposure: &ExposureFeatures, ros: RosLevel) -> RosFeatures {
    let mut oxidation_prone = Vec::with_capacity(protein.positions.len());
    let mut deamidation_prone = Vec::with_capacity(protein.positions.len());
    let mut exposed_ox = 0usize;

    for (idx, residue_ref) in protein.residue_refs.iter().enumerate() {
        let residue =
            &protein.structure.chains[residue_ref.chain_index].residues[residue_ref.residue_index];
        let ox = residue.aa.is_oxidation_prone();
        let deam = residue.aa.is_deamidation_prone();
        oxidation_prone.push(ox);
        deamidation_prone.push(deam);
        if ox && exposure.exposure_estimate[idx] > 0.6 {
            exposed_ox += 1;
        }
    }

    let exposed_oxidation_fraction = if protein.positions.is_empty() {
        0.0
    } else {
        exposed_ox as f32 / protein.positions.len() as f32
    };

    let scale = match ros {
        RosLevel::Low => constants::ROS_LOW_SCALE,
        RosLevel::Normal => constants::ROS_NORMAL_SCALE,
        RosLevel::High => constants::ROS_HIGH_SCALE,
    };

    let ros_risk = exposed_oxidation_fraction * scale;

    RosFeatures {
        oxidation_prone,
        deamidation_prone,
        exposed_oxidation_fraction,
        ros_risk,
    }
}
