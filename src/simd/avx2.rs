#[cfg(target_arch = "x86_64")]
use std::arch::x86_64::*;

use crate::model::SoaPositions;

/// # Safety
/// Caller must ensure `avx2` and `fma` are available on the host CPU.
#[target_feature(enable = "avx2,fma")]
pub unsafe fn count_within_cutoff_avx2(
    positions: &SoaPositions,
    query: usize,
    candidates: &[u32],
    cutoff2: f32,
) -> usize {
    unsafe {
        let xs_ptr = positions.x.as_ptr();
        let ys_ptr = positions.y.as_ptr();
        let zs_ptr = positions.z.as_ptr();

        let xi = _mm256_set1_ps(positions.x[query]);
        let yi = _mm256_set1_ps(positions.y[query]);
        let zi = _mm256_set1_ps(positions.z[query]);
        let cutoff_v = _mm256_set1_ps(cutoff2);

        let mut count = 0usize;
        let len = candidates.len();
        let mut idx = 0usize;

        while idx + 8 <= len {
            let vidx = _mm256_loadu_si256(candidates.as_ptr().add(idx) as *const __m256i);
            let vx = _mm256_i32gather_ps::<4>(xs_ptr, vidx);
            let vy = _mm256_i32gather_ps::<4>(ys_ptr, vidx);
            let vz = _mm256_i32gather_ps::<4>(zs_ptr, vidx);

            let dx = _mm256_sub_ps(vx, xi);
            let dy = _mm256_sub_ps(vy, yi);
            let dz = _mm256_sub_ps(vz, zi);
            let d2 = _mm256_fmadd_ps(dz, dz, _mm256_fmadd_ps(dy, dy, _mm256_mul_ps(dx, dx)));
            let mask = _mm256_cmp_ps::<{ _CMP_LE_OQ }>(d2, cutoff_v);
            let bits = _mm256_movemask_ps(mask) as u32;
            count += bits.count_ones() as usize;
            idx += 8;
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
