use kira_protein_longevity_analysis::io::read_structure;
use kira_protein_longevity_analysis::model::{Environment, RosLevel};
use kira_protein_longevity_analysis::pipeline::analyze_one;
use kira_protein_longevity_analysis::simd::dispatch::BackendRequest;
use std::path::Path;

fn analyze_at_ph(ph: f32) -> kira_protein_longevity_analysis::model::ProteinResult {
    let structure = read_structure(Path::new("1LYZ.cif")).expect("read 1LYZ.cif");
    let env = Environment {
        ph,
        ros: RosLevel::Normal,
        temp_c: 37.0,
    };
    analyze_one(structure, BackendRequest::Scalar, &env)
}

#[test]
fn test_ph_monotonic_score_and_delta() {
    let r74 = analyze_at_ph(7.4);
    let r45 = analyze_at_ph(4.5);
    let r20 = analyze_at_ph(2.0);

    assert!(r74.robustness.score > r45.robustness.score);
    assert!(r45.robustness.score > r20.robustness.score);

    assert!(r45.robustness.delta_vs_neutral.abs() > 1e-6);
    assert!(r20.robustness.delta_vs_neutral.abs() > 1e-6);
}
