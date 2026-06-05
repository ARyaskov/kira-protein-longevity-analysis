use kira_protein_longevity_analysis::model::Vec3;
use kira_protein_longevity_analysis::pipeline::grid::Grid;

#[test]
fn grid_finds_self_in_singleton() {
    let pts = vec![Vec3::new(0.0, 0.0, 0.0)];
    let mut g = Grid::new(2.0);
    g.build(&pts);
    let mut buf = Vec::new();
    g.fill_candidates(pts[0], &mut buf);
    assert_eq!(buf, vec![0]);
}

#[test]
fn grid_groups_close_points() {
    let pts: Vec<Vec3> = (0..10).map(|i| Vec3::new(i as f32, 0.0, 0.0)).collect();
    let mut g = Grid::new(2.0);
    g.build(&pts);
    let mut buf = Vec::new();
    g.fill_candidates(pts[5], &mut buf);
    buf.sort_unstable();
    assert!(buf.contains(&5));
    assert!(buf.iter().all(|&i| (i as i32 - 5).abs() <= 3));
}

#[test]
fn grid_deterministic() {
    let pts: Vec<Vec3> = (0..32)
        .map(|i| Vec3::new(i as f32 * 0.5, (i % 3) as f32, 0.0))
        .collect();
    let mut g = Grid::new(3.0);
    g.build(&pts);
    let mut a = Vec::new();
    let mut b = Vec::new();
    g.fill_candidates(pts[7], &mut a);
    g.fill_candidates(pts[7], &mut b);
    assert_eq!(a, b);
}

#[test]
fn grid_candidates_match_across_calls() {
    let positions = vec![
        Vec3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(3.0, 0.0, 0.0),
    ];
    let mut grid = Grid::new(2.0);
    grid.build(&positions);

    let mut first = Vec::new();
    let mut second = Vec::new();
    grid.fill_candidates(positions[1], &mut first);
    grid.fill_candidates(positions[1], &mut second);
    assert_eq!(first, second);
    assert!(first.contains(&1));
}
