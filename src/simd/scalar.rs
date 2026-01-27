use crate::model::SoaPositions;

pub fn count_within_cutoff_scalar(
    positions: &SoaPositions,
    i: usize,
    candidates: &[usize],
    cutoff2: f32,
) -> usize {
    let xi = positions.x[i];
    let yi = positions.y[i];
    let zi = positions.z[i];
    let mut count = 0usize;
    for &j in candidates {
        let dx = positions.x[j] - xi;
        let dy = positions.y[j] - yi;
        let dz = positions.z[j] - zi;
        let d2 = dx * dx + dy * dy + dz * dz;
        if d2 <= cutoff2 {
            count += 1;
        }
    }
    count
}
