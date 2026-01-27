pub mod grid;
mod stage0_io;
mod stage1_normalize;
mod stage2_contacts;
mod stage3_exposure;
mod stage4_strain;
mod stage5_ph_electrostatics;
mod stage6_ros;
mod stage7_temp;
mod stage8_score;
mod stage9_output;

use anyhow::Result;
use rayon::prelude::*;
use std::path::Path;
use std::time::Instant;

use crate::cli::{AnalyzeArgs, BackendArg, RosLevelArg};
use crate::model::{Environment, ProteinResult, RosLevel};
use crate::simd::dispatch::BackendRequest;

pub struct Pipeline {
    backend: BackendRequest,
    verbose: bool,
}

impl Pipeline {
    pub fn new(args: AnalyzeArgs) -> Result<Self> {
        let backend = match args.backend {
            BackendArg::Scalar => BackendRequest::Scalar,
            BackendArg::Simd => BackendRequest::Simd,
        };
        rayon::ThreadPoolBuilder::new()
            .num_threads(args.threads)
            .build_global()
            .ok();
        Ok(Self {
            backend,
            verbose: args.verbose,
        })
    }

    pub fn run(&self, args: AnalyzeArgs) -> Result<()> {
        let env = Environment {
            ph: args.ph,
            ros: match args.ros {
                RosLevelArg::Low => RosLevel::Low,
                RosLevelArg::Normal => RosLevel::Normal,
                RosLevelArg::High => RosLevel::High,
            },
            temp_c: args.temp_c,
        };

        let t0 = Instant::now();
        let inputs = stage0_io::load_structures(Path::new(&args.input))?;
        if self.verbose {
            eprintln!(
                "stage0_io: loaded {} structures in {:.2?}",
                inputs.len(),
                t0.elapsed()
            );
        }

        let results: Vec<(usize, ProteinResult)> = inputs
            .par_iter()
            .enumerate()
            .map(|(idx, protein)| {
                let t1 = Instant::now();
                let normalized = stage1_normalize::run(protein.clone());
                let contacts = stage2_contacts::run(&normalized, self.backend);
                let exposure = stage3_exposure::run(&normalized, &contacts);
                let strain = stage4_strain::run(&normalized, &contacts);
                let ph = stage5_ph_electrostatics::run(&normalized, &contacts, &exposure, env.ph);
                let ros = stage6_ros::run(&normalized, &exposure, env.ros);
                let temp = stage7_temp::run(&exposure, env.temp_c);
                let analysis = stage8_score::run(
                    &normalized,
                    &contacts,
                    &exposure,
                    &strain,
                    &ph,
                    &ros,
                    &temp,
                    &env,
                );
                if self.verbose {
                    eprintln!("protein {}: {:.2?}", protein.id, t1.elapsed());
                }
                (idx, analysis)
            })
            .collect();

        let mut results_sorted = results;
        results_sorted.sort_by_key(|(idx, _)| *idx);
        let results_only: Vec<ProteinResult> = results_sorted.into_iter().map(|(_, r)| r).collect();

        stage9_output::write_output(results_only, env, args.format, args.out, args.short)?;
        Ok(())
    }
}

pub fn clamp01(value: f32) -> f32 {
    if value < 0.0 {
        0.0
    } else if value > 1.0 {
        1.0
    } else {
        value
    }
}
