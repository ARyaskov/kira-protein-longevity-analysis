use kira_protein_longevity_analysis::model::Vec3;
use kira_protein_longevity_analysis::pipeline::grid::Grid;

#[test]
fn test_grid_candidate_determinism() {
    let positions = vec![
        Vec3 {
            x: 0.0,
            y: 0.0,
            z: 0.0,
        },
        Vec3 {
            x: 1.0,
            y: 0.0,
            z: 0.0,
        },
        Vec3 {
            x: 2.0,
            y: 0.0,
            z: 0.0,
        },
        Vec3 {
            x: 3.0,
            y: 0.0,
            z: 0.0,
        },
    ];
    let mut grid = Grid::new(2.0);
    grid.build(&positions);

    let key = grid.cell_key(positions[1]);
    let first = grid.candidates(key);
    let second = grid.candidates(key);
    assert_eq!(first, second);
}
