use anyhow::{Context, Result};
use serde_json::to_writer_pretty;
use std::fs::File;
use std::io::{self, Write};
use std::path::PathBuf;

use crate::cli::OutputFormatArg;
use crate::model::{AnalysisResult, Environment, ProteinResult};

pub fn write_output(
    mut results: Vec<ProteinResult>,
    env: Environment,
    format: OutputFormatArg,
    out: Option<PathBuf>,
    short: bool,
) -> Result<()> {
    if short {
        for result in &mut results {
            result.residues.clear();
        }
    }

    match format {
        OutputFormatArg::Json => write_json(results, env, out),
        OutputFormatArg::Tsv => write_tsv(results, out),
    }
}

fn write_json(results: Vec<ProteinResult>, env: Environment, out: Option<PathBuf>) -> Result<()> {
    let payload = AnalysisResult {
        schema_version: 1,
        tool: "kira-protein-longevity-analysis".to_string(),
        env,
        results,
    };
    match out {
        Some(path) => {
            let file = File::create(&path).with_context(|| format!("create {:?}", path))?;
            to_writer_pretty(file, &payload).context("serialize json")?;
        }
        None => {
            let stdout = io::stdout();
            let handle = stdout.lock();
            to_writer_pretty(handle, &payload).context("serialize json")?;
        }
    }
    Ok(())
}

fn write_tsv(results: Vec<ProteinResult>, out: Option<PathBuf>) -> Result<()> {
    let mut writer: Box<dyn Write> = match out {
        Some(path) => Box::new(File::create(&path).with_context(|| format!("create {:?}", path))?),
        None => Box::new(io::stdout()),
    };
    writeln!(
        writer,
        "protein_id\tlength\tchains\trobustness\tdelta_vs_neutral\tverdict"
    )?;
    for result in results {
        writeln!(
            writer,
            "{}\t{}\t{}\t{:.3}\t{:.3}\t{}",
            result.protein_id,
            result.length,
            result.chains,
            result.robustness.score,
            result.robustness.delta_vs_neutral,
            result.robustness.verdict
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::read_structure;
    use crate::model::{AnalysisResult, Environment, RosLevel};
    use crate::pipeline::{
        stage1_normalize, stage2_contacts, stage3_exposure, stage4_strain,
        stage5_ph_electrostatics, stage6_ros, stage7_temp, stage8_score,
    };
    use crate::simd::dispatch::BackendRequest;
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
                for v in arr {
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

    #[test]
    fn test_golden_output_fixture() {
        let fixture = Path::new("tests/fixtures/simple.pdb");
        let expected_path = Path::new("tests/fixtures/expected.json");
        let structure = read_structure(fixture).expect("read fixture");
        let normalized = stage1_normalize::run(structure);
        let contacts = stage2_contacts::run(&normalized, BackendRequest::Scalar);
        let exposure = stage3_exposure::run(&normalized, &contacts);
        let strain = stage4_strain::run(&normalized, &contacts);
        let ph = stage5_ph_electrostatics::run(&normalized, &contacts, &exposure, 3.0);
        let ros = stage6_ros::run(&normalized, &exposure, RosLevel::Normal);
        let temp = stage7_temp::run(&exposure, 37.0);
        let env = Environment {
            ph: 3.0,
            ros: RosLevel::Normal,
            temp_c: 37.0,
        };
        let result = stage8_score::run(
            &normalized,
            &contacts,
            &exposure,
            &strain,
            &ph,
            &ros,
            &temp,
            &env,
        );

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
        assert_eq!(actual, expected);
    }
}
