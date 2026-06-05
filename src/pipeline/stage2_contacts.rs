use crate::model::{ContactFeatures, NormalizedProtein, constants};
use crate::pipeline::grid::Grid;
use crate::simd::dispatch::{BackendRequest, Dispatcher};

/// One grid at `EXPOSURE_CUTOFF` is reused for both cutoffs.
pub fn run(protein: &NormalizedProtein, backend: BackendRequest) -> ContactFeatures {
    let dispatcher = Dispatcher::new(backend);
    let n = protein.positions.len();

    let cutoff_exposure = constants::EXPOSURE_CUTOFF;
    let cutoff_contact2 = constants::CONTACT_CUTOFF * constants::CONTACT_CUTOFF;
    let cutoff_exposure2 = cutoff_exposure * cutoff_exposure;

    let mut grid = Grid::new(cutoff_exposure);
    grid.build(&protein.positions);

    let mut local_contact_count = vec![0u16; n];
    let mut neighbor_count_large = vec![0u16; n];
    let mut buf: Vec<u32> = Vec::with_capacity(128);
    let mut close_buf: Vec<u32> = Vec::with_capacity(128);

    for i in 0..n {
        grid.fill_candidates(protein.positions[i], &mut buf);

        let self_id = i as u32;
        if let Some(pos) = buf.iter().position(|&x| x == self_id) {
            buf.swap_remove(pos);
        }

        let total = dispatcher.count_within_cutoff(&protein.soa, i, &buf, cutoff_exposure2);
        neighbor_count_large[i] = total.min(u16::MAX as usize) as u16;

        close_buf.clear();
        for &j in &buf {
            let ju = j as usize;
            let dx = protein.soa.x[ju] - protein.soa.x[i];
            let dy = protein.soa.y[ju] - protein.soa.y[i];
            let dz = protein.soa.z[ju] - protein.soa.z[i];
            let d2 = dx.mul_add(dx, dy.mul_add(dy, dz * dz));
            if d2 <= cutoff_contact2 {
                close_buf.push(j);
            }
        }
        local_contact_count[i] = close_buf.len().min(u16::MAX as usize) as u16;
    }

    ContactFeatures {
        local_contact_count,
        neighbor_count_large,
    }
}
