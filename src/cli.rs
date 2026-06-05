use clap::{Parser, Subcommand, ValueEnum};
use std::num::NonZeroUsize;
use std::path::PathBuf;

use crate::model::RosLevel;
use crate::simd::dispatch::BackendRequest;

#[derive(Parser, Debug, Clone)]
#[command(name = "kira-protein-longevity-analysis")]
#[command(about = "Protein robustness and fragility analysis")]
#[command(version, author)]
pub struct Cli {
    #[command(subcommand)]
    pub command: Commands,
}

#[derive(Subcommand, Debug, Clone)]
pub enum Commands {
    #[command(about = "Analyze protein structures")]
    Analyze(AnalyzeArgs),
    #[command(about = "Print version")]
    Version,
}

fn default_threads() -> usize {
    std::thread::available_parallelism()
        .map(NonZeroUsize::get)
        .unwrap_or(1)
}

#[derive(Parser, Debug, Clone)]
pub struct AnalyzeArgs {
    #[arg(long, value_name = "FILE_OR_DIR")]
    pub input: PathBuf,

    #[arg(long, value_name = "FASTA")]
    pub fasta: Option<PathBuf>,

    #[arg(long, default_value_t = 7.4)]
    pub ph: f32,

    #[arg(long, value_enum, default_value_t = RosLevelArg::Normal)]
    pub ros: RosLevelArg,

    #[arg(long, default_value_t = 37.0)]
    pub temp_c: f32,

    #[arg(long, value_name = "N", default_value_t = default_threads())]
    pub threads: usize,

    #[arg(long, value_enum, default_value_t = BackendArg::Simd)]
    pub backend: BackendArg,

    #[arg(long, value_enum, default_value_t = OutputFormatArg::Json)]
    pub format: OutputFormatArg,

    #[arg(long, value_name = "FILE")]
    pub out: Option<PathBuf>,

    #[arg(long)]
    pub short: bool,

    #[arg(long)]
    pub verbose: bool,
}

#[derive(ValueEnum, Debug, Clone, Copy, PartialEq, Eq)]
pub enum RosLevelArg {
    Low,
    Normal,
    High,
}

#[derive(ValueEnum, Debug, Clone, Copy, PartialEq, Eq)]
pub enum BackendArg {
    Scalar,
    Simd,
}

#[derive(ValueEnum, Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputFormatArg {
    Json,
    Tsv,
}

impl From<RosLevelArg> for RosLevel {
    fn from(value: RosLevelArg) -> Self {
        match value {
            RosLevelArg::Low => RosLevel::Low,
            RosLevelArg::Normal => RosLevel::Normal,
            RosLevelArg::High => RosLevel::High,
        }
    }
}

impl From<BackendArg> for BackendRequest {
    fn from(value: BackendArg) -> Self {
        match value {
            BackendArg::Scalar => BackendRequest::Scalar,
            BackendArg::Simd => BackendRequest::Simd,
        }
    }
}
