#[cfg(target_arch = "aarch64")]
use std::arch::aarch64::*;

use crate::model::SoaPositions;

/// # Safety
/// Caller must ensure `neon` is available on the host CPU.
#[target_feature(enable = "neon")]
pub unsafe fn count_within_cutoff_neon(
    positions: &SoaPositions,
    query: usize,
    candidates: &[u32],
    cutoff2: f32,
) -> usize {
    unsafe {
        let xi = vdupq_n_f32(positions.x[query]);
        let yi = vdupq_n_f32(positions.y[query]);
        let zi = vdupq_n_f32(positions.z[query]);
        let cutoff = vdupq_n_f32(cutoff2);

        let mut count = 0usize;
        let len = candidates.len();
        let mut idx = 0usize;

        while idx + 4 <= len {
            let j0 = candidates[idx] as usize;
            let j1 = candidates[idx + 1] as usize;
            let j2 = candidates[idx + 2] as usize;
            let j3 = candidates[idx + 3] as usize;
            let xs = [
                positions.x[j0],
                positions.x[j1],
                positions.x[j2],
                positions.x[j3],
            ];
            let ys = [
                positions.y[j0],
                positions.y[j1],
                positions.y[j2],
                positions.y[j3],
            ];
            let zs = [
                positions.z[j0],
                positions.z[j1],
                positions.z[j2],
                positions.z[j3],
            ];

            let vx = vld1q_f32(xs.as_ptr());
            let vy = vld1q_f32(ys.as_ptr());
            let vz = vld1q_f32(zs.as_ptr());

            let dx = vsubq_f32(vx, xi);
            let dy = vsubq_f32(vy, yi);
            let dz = vsubq_f32(vz, zi);
            let d2 = vfmaq_f32(vfmaq_f32(vmulq_f32(dx, dx), dy, dy), dz, dz);

            // Nibble-pack movemask: each passing lane contributes 0xF.
            let mask = vcleq_f32(d2, cutoff);
            let nibble = vshrn_n_u16::<4>(vreinterpretq_u16_u32(mask));
            let packed = vget_lane_u64::<0>(vreinterpret_u64_u8(nibble));
            count += packed.count_ones() as usize / 4;
            idx += 4;
        }

        let xi_s = positions.x[query];
        let yi_s = positions.y[query];
        let zi_s = positions.z[query];
        while idx < len {
            let j = candidates[idx] as usize;
            let dx = positions.x[j] - xi_s;
            let dy = positions.y[j] - yi_s;
            let dz = positions.z[j] - zi_s;
            let d2 = dx.mul_add(dx, dy.mul_add(dy, dz * dz));
            count += (d2 <= cutoff2) as usize;
            idx += 1;
        }
        count
    }
}
