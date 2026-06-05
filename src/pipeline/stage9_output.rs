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
