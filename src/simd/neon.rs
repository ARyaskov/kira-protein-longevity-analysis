#[cfg(target_arch = "aarch64")]
use std::arch::aarch64::*;

use crate::model::SoaPositions;

#[target_feature(enable = "neon")]
pub unsafe fn count_within_cutoff_neon(
    positions: &SoaPositions,
    i: usize,
    candidates: &[usize],
    cutoff2: f32,
) -> usize {
    let xi = vdupq_n_f32(positions.x[i]);
    let yi = vdupq_n_f32(positions.y[i]);
    let zi = vdupq_n_f32(positions.z[i]);
    let cutoff = vdupq_n_f32(cutoff2);

    let mut count = 0usize;
    let mut idx = 0usize;
    let len = candidates.len();
    while idx + 4 <= len {
        let mut xs = [0.0f32; 4];
        let mut ys = [0.0f32; 4];
        let mut zs = [0.0f32; 4];
        for lane in 0..4 {
            let j = candidates[idx + lane];
            xs[lane] = positions.x[j];
            ys[lane] = positions.y[j];
            zs[lane] = positions.z[j];
        }
        let vx = vld1q_f32(xs.as_ptr());
        let vy = vld1q_f32(ys.as_ptr());
        let vz = vld1q_f32(zs.as_ptr());
        let dx = vsubq_f32(vx, xi);
        let dy = vsubq_f32(vy, yi);
        let dz = vsubq_f32(vz, zi);
        let d2 = vaddq_f32(
            vmulq_f32(dx, dx),
            vaddq_f32(vmulq_f32(dy, dy), vmulq_f32(dz, dz)),
        );
        let mask = vcleq_f32(d2, cutoff);
        let m0 = vgetq_lane_u32(mask, 0);
        let m1 = vgetq_lane_u32(mask, 1);
        let m2 = vgetq_lane_u32(mask, 2);
        let m3 = vgetq_lane_u32(mask, 3);
        count += ((m0 != 0) as usize)
            + ((m1 != 0) as usize)
            + ((m2 != 0) as usize)
            + ((m3 != 0) as usize);
        idx += 4;
    }
    while idx < len {
        let j = candidates[idx];
        let dx = positions.x[j] - positions.x[i];
        let dy = positions.y[j] - positions.y[i];
        let dz = positions.z[j] - positions.z[i];
        let d2 = dx * dx + dy * dy + dz * dz;
        if d2 <= cutoff2 {
            count += 1;
        }
        idx += 1;
    }
    count
}
