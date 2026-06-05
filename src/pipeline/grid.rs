//! CSR uniform grid for fixed-radius neighbour queries.

use crate::model::Vec3;

#[derive(Debug, Clone)]
pub struct Grid {
    inv_cell: f32,
    origin: [i32; 3],
    dims: [usize; 3],
    cell_starts: Vec<u32>,
    cell_items: Vec<u32>,
}

impl Grid {
    pub fn new(cell_size: f32) -> Self {
        assert!(cell_size > 0.0, "cell_size must be positive");
        Self {
            inv_cell: 1.0 / cell_size,
            origin: [0, 0, 0],
            dims: [0, 0, 0],
            cell_starts: Vec::new(),
            cell_items: Vec::new(),
        }
    }

    pub fn build(&mut self, positions: &[Vec3]) {
        let n = positions.len();
        self.cell_starts.clear();
        self.cell_items.clear();
        self.cell_items.resize(n, 0);

        if n == 0 {
            self.origin = [0, 0, 0];
            self.dims = [0, 0, 0];
            self.cell_starts.push(0);
            return;
        }

        let inv = self.inv_cell;
        let (mut lo, mut hi) = ([i32::MAX; 3], [i32::MIN; 3]);
        for p in positions {
            let ix = (p.x * inv).floor() as i32;
            let iy = (p.y * inv).floor() as i32;
            let iz = (p.z * inv).floor() as i32;
            lo[0] = lo[0].min(ix);
            lo[1] = lo[1].min(iy);
            lo[2] = lo[2].min(iz);
            hi[0] = hi[0].max(ix);
            hi[1] = hi[1].max(iy);
            hi[2] = hi[2].max(iz);
        }
        let dims = [
            (hi[0] - lo[0] + 1).max(1) as usize,
            (hi[1] - lo[1] + 1).max(1) as usize,
            (hi[2] - lo[2] + 1).max(1) as usize,
        ];
        let cells = dims[0] * dims[1] * dims[2];
        self.origin = lo;
        self.dims = dims;

        self.cell_starts.resize(cells + 1, 0);

        for p in positions {
            let c = self.linear_cell(*p);
            self.cell_starts[c + 1] += 1;
        }
        for i in 1..=cells {
            self.cell_starts[i] += self.cell_starts[i - 1];
        }

        let mut cursor = self.cell_starts.clone();
        for (idx, p) in positions.iter().enumerate() {
            let c = self.linear_cell(*p);
            let slot = &mut cursor[c];
            self.cell_items[*slot as usize] = idx as u32;
            *slot += 1;
        }
    }

    #[inline]
    fn linear_cell(&self, p: Vec3) -> usize {
        let inv = self.inv_cell;
        let ix = ((p.x * inv).floor() as i32 - self.origin[0]) as usize;
        let iy = ((p.y * inv).floor() as i32 - self.origin[1]) as usize;
        let iz = ((p.z * inv).floor() as i32 - self.origin[2]) as usize;
        (iz * self.dims[1] + iy) * self.dims[0] + ix
    }

    #[inline]
    fn cell_components(&self, p: Vec3) -> [i32; 3] {
        let inv = self.inv_cell;
        [
            (p.x * inv).floor() as i32 - self.origin[0],
            (p.y * inv).floor() as i32 - self.origin[1],
            (p.z * inv).floor() as i32 - self.origin[2],
        ]
    }

    /// Visits each index in the 3×3×3 stencil centred on `query`. May yield
    /// `query`'s own index if it was used to build the grid.
    #[inline]
    pub fn for_each_candidate<F>(&self, query: Vec3, mut f: F)
    where
        F: FnMut(u32),
    {
        if self.cell_items.is_empty() {
            return;
        }
        let c = self.cell_components(query);
        let (dx0, dx1) = clamp_range(c[0], self.dims[0]);
        let (dy0, dy1) = clamp_range(c[1], self.dims[1]);
        let (dz0, dz1) = clamp_range(c[2], self.dims[2]);
        let (dx, dy) = (self.dims[0], self.dims[1]);

        for kz in dz0..=dz1 {
            for ky in dy0..=dy1 {
                let row_base = (kz * dy + ky) * dx;
                for kx in dx0..=dx1 {
                    let cell = row_base + kx;
                    let lo = self.cell_starts[cell] as usize;
                    let hi = self.cell_starts[cell + 1] as usize;
                    for &item in &self.cell_items[lo..hi] {
                        f(item);
                    }
                }
            }
        }
    }

    pub fn fill_candidates(&self, query: Vec3, buf: &mut Vec<u32>) -> usize {
        buf.clear();
        self.for_each_candidate(query, |idx| buf.push(idx));
        buf.len()
    }
}

#[inline]
fn clamp_range(centre: i32, dim: usize) -> (usize, usize) {
    let lo = (centre - 1).max(0) as usize;
    let hi = (centre + 1).min(dim as i32 - 1).max(0) as usize;
    (lo.min(dim.saturating_sub(1)), hi.min(dim.saturating_sub(1)))
}
