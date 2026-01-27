use crate::model::{ContactFeatures, NormalizedProtein, constants};
use crate::pipeline::grid::Grid;
use crate::simd::dispatch::{BackendRequest, Dispatcher};

pub fn run(protein: &NormalizedProtein, backend: BackendRequest) -> ContactFeatures {
    let mut grid = Grid::new(constants::CONTACT_CUTOFF);
    grid.build(&protein.positions);

    let dispatcher = Dispatcher::new(backend);

    let local_contact_count =
        neighbor_counts(&grid, protein, constants::CONTACT_CUTOFF, &dispatcher);

    let mut grid_large = Grid::new(constants::EXPOSURE_CUTOFF);
    grid_large.build(&protein.positions);
    let neighbor_count_large = neighbor_counts(
        &grid_large,
        protein,
        constants::EXPOSURE_CUTOFF,
        &dispatcher,
    );

    ContactFeatures {
        local_contact_count,
        neighbor_count_large,
    }
}

fn neighbor_counts(
    grid: &Grid,
    protein: &NormalizedProtein,
    cutoff: f32,
    dispatcher: &Dispatcher,
) -> Vec<u16> {
    let mut counts = vec![0u16; protein.positions.len()];
    let cutoff2 = cutoff * cutoff;
    for i in 0..protein.positions.len() {
        let key = grid.cell_key(protein.positions[i]);
        let mut candidates = grid.candidates(key);
        candidates.retain(|&j| j != i);
        let count = dispatcher.count_within_cutoff(&protein.soa, i, &candidates, cutoff2);
        counts[i] = count.min(u16::MAX as usize) as u16;
    }
    counts
}
