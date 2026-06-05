use crate::model::{ExposureFeatures, NormalizedProtein, RosFeatures, RosLevel, constants};

pub fn run(protein: &NormalizedProtein, exposure: &ExposureFeatures, ros: RosLevel) -> RosFeatures {
    let n = protein.positions.len();
    let mut oxidation_prone = Vec::with_capacity(n);
    let mut deamidation_prone = Vec::with_capacity(n);
    let mut exposed_ox = 0usize;

    for (i, &aa) in protein.aa_seq.iter().enumerate() {
        let ox = aa.is_oxidation_prone();
        let deam = aa.is_deamidation_prone();
        oxidation_prone.push(ox);
        deamidation_prone.push(deam);
        if ox && exposure.exposure_estimate[i] > 0.6 {
            exposed_ox += 1;
        }
    }

    let exposed_oxidation_fraction = if n == 0 {
        0.0
    } else {
        exposed_ox as f32 / n as f32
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
