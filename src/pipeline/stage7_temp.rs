use crate::model::{ExposureFeatures, TempFeatures, constants};
use crate::pipeline::clamp01;

pub fn run(exposure: &ExposureFeatures, temp_c: f32) -> TempFeatures {
    let base = (1.0 - exposure.core_packing) * 0.6 + exposure.exposed_hydrophobic_load * 0.4;
    let delta = (temp_c - 37.0) / 10.0;
    let scale = (1.0 + delta).clamp(0.5, 2.0);
    let temp_risk = clamp01(base * scale * constants::TEMP_SCALE);
    let temp_risk_base = clamp01(base * constants::TEMP_SCALE);
    TempFeatures {
        temp_risk,
        temp_risk_base,
    }
}
