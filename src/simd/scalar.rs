use crate::model::SoaPositions;

#[inline]
pub fn count_within_cutoff_scalar(
    positions: &SoaPositions,
    query: usize,
    candidates: &[u32],
    cutoff2: f32,
) -> usize {
    let xi = positions.x[query];
    let yi = positions.y[query];
    let zi = positions.z[query];
    let xs = positions.x.as_slice();
    let ys = positions.y.as_slice();
    let zs = positions.z.as_slice();
    let mut count = 0usize;
    for &j in candidates {
        let j = j as usize;
        let dx = xs[j] - xi;
        let dy = ys[j] - yi;
        let dz = zs[j] - zi;
        let d2 = dx.mul_add(dx, dy.mul_add(dy, dz * dz));
        count += (d2 <= cutoff2) as usize;
    }
    count
}
