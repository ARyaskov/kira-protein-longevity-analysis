use rustc_hash::FxHashMap;

use crate::model::Vec3;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct CellKey(pub i32, pub i32, pub i32);

#[derive(Debug)]
pub struct Grid {
    cell_size: f32,
    inv_cell: f32,
    map: FxHashMap<CellKey, Vec<usize>>,
}

impl Grid {
    pub fn new(cell_size: f32) -> Self {
        Self {
            cell_size,
            inv_cell: 1.0 / cell_size,
            map: FxHashMap::default(),
        }
    }

    pub fn build(&mut self, positions: &[Vec3]) {
        self.map.clear();
        for (idx, pos) in positions.iter().enumerate() {
            let key = self.cell_key(*pos);
            self.map.entry(key).or_default().push(idx);
        }
    }

    pub fn cell_key(&self, pos: Vec3) -> CellKey {
        let ix = (pos.x * self.inv_cell).floor() as i32;
        let iy = (pos.y * self.inv_cell).floor() as i32;
        let iz = (pos.z * self.inv_cell).floor() as i32;
        CellKey(ix, iy, iz)
    }

    pub fn neighbor_cells(&self, key: CellKey) -> [CellKey; 27] {
        let mut cells = [CellKey(0, 0, 0); 27];
        let mut idx = 0usize;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    cells[idx] = CellKey(key.0 + dx, key.1 + dy, key.2 + dz);
                    idx += 1;
                }
            }
        }
        cells
    }

    pub fn candidates(&self, key: CellKey) -> Vec<usize> {
        let mut list = Vec::new();
        for neighbor in self.neighbor_cells(key) {
            if let Some(indices) = self.map.get(&neighbor) {
                list.extend_from_slice(indices);
            }
        }
        list
    }
}
