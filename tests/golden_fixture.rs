use kira_protein_longevity_analysis::io::read_structure;
use kira_protein_longevity_analysis::model::{AnalysisResult, Environment, RosLevel};
use kira_protein_longevity_analysis::pipeline::analyze_one;
use kira_protein_longevity_analysis::simd::dispatch::BackendRequest;
use serde_json::Value;
use std::fs;
use std::path::Path;

fn round_value(value: &mut Value) {
    match value {
        Value::Number(num) => {
            if let Some(f) = num.as_f64() {
                let rounded = (f * 1000.0).round() / 1000.0;
                *value = Value::Number(serde_json::Number::from_f64(rounded).unwrap());
            }
        }
        Value::Array(arr) => {
            for v in arr.iter_mut() {
                round_value(v);
            }
        }
        Value::Object(map) => {
            for v in map.values_mut() {
                round_value(v);
            }
        }
        _ => {}
    }
}

/// Drop empty-array keys so `skip_serializing_if` matches hand-edited fixtures.
fn strip_empty_arrays(value: &mut Value) {
    match value {
        Value::Array(arr) => {
            for v in arr.iter_mut() {
                strip_empty_arrays(v);
            }
        }
        Value::Object(map) => {
            map.retain(|_, v| !matches!(v, Value::Array(a) if a.is_empty()));
            for v in map.values_mut() {
                strip_empty_arrays(v);
            }
        }
        _ => {}
    }
}

#[test]
fn golden_output_matches_fixture() {
    let fixture = Path::new("tests/fixtures/simple.pdb");
    let expected_path = Path::new("tests/fixtures/expected.json");
    let structure = read_structure(fixture).expect("read fixture");
    let env = Environment {
        ph: 3.0,
        ros: RosLevel::Normal,
        temp_c: 37.0,
    };
    let result = analyze_one(structure, BackendRequest::Scalar, &env);

    let payload = AnalysisResult {
        schema_version: 1,
        tool: "kira-protein-longevity-analysis".to_string(),
        env,
        results: vec![result],
    };

    let mut actual = serde_json::to_value(payload).unwrap();
    let mut expected: Value =
        serde_json::from_str(&fs::read_to_string(expected_path).unwrap()).unwrap();
    round_value(&mut actual);
    round_value(&mut expected);
    strip_empty_arrays(&mut actual);
    strip_empty_arrays(&mut expected);
    assert_eq!(actual, expected);
}
