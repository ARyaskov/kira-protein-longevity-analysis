#[cfg(target_arch = "x86_64")]
use std::arch::x86_64::*;

use crate::model::SoaPositions;

#[target_feature(enable = "avx2")]
pub unsafe fn count_within_cutoff_avx2(
    positions: &SoaPositions,
    i: usize,
    candidates: &[usize],
    cutoff2: f32,
) -> usize {
    let xi = _mm256_set1_ps(positions.x[i]);
    let yi = _mm256_set1_ps(positions.y[i]);
    let zi = _mm256_set1_ps(positions.z[i]);
    let cutoff = _mm256_set1_ps(cutoff2);

    let mut count = 0usize;
    let mut idx = 0usize;
    let len = candidates.len();
    while idx + 8 <= len {
        let mut xs = [0.0f32; 8];
        let mut ys = [0.0f32; 8];
        let mut zs = [0.0f32; 8];
        for lane in 0..8 {
            let j = candidates[idx + lane];
            xs[lane] = positions.x[j];
            ys[lane] = positions.y[j];
            zs[lane] = positions.z[j];
        }
        let vx = _mm256_loadu_ps(xs.as_ptr());
        let vy = _mm256_loadu_ps(ys.as_ptr());
        let vz = _mm256_loadu_ps(zs.as_ptr());
        let dx = _mm256_sub_ps(vx, xi);
        let dy = _mm256_sub_ps(vy, yi);
        let dz = _mm256_sub_ps(vz, zi);
        let d2 = _mm256_add_ps(
            _mm256_mul_ps(dx, dx),
            _mm256_add_ps(_mm256_mul_ps(dy, dy), _mm256_mul_ps(dz, dz)),
        );
        let mask = _mm256_cmp_ps(d2, cutoff, _CMP_LE_OQ);
        let bits = _mm256_movemask_ps(mask) as u32;
        count += bits.count_ones() as usize;
        idx += 8;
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
