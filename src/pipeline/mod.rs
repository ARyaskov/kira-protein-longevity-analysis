pub mod grid;
#[doc(hidden)]
pub mod stage0_io;
#[doc(hidden)]
pub mod stage1_normalize;
#[doc(hidden)]
pub mod stage2_contacts;
#[doc(hidden)]
pub mod stage3_exposure;
#[doc(hidden)]
pub mod stage4_strain;
#[doc(hidden)]
pub mod stage5_ph_electrostatics;
#[doc(hidden)]
pub mod stage6_ros;
#[doc(hidden)]
pub mod stage7_temp;
#[doc(hidden)]
pub mod stage8_score;
#[doc(hidden)]
pub mod stage9_output;

use anyhow::Result;
use rayon::prelude::*;
use std::io::{self, Write};
use std::path::Path;
use std::sync::Mutex;
use std::time::Instant;

use crate::cli::AnalyzeArgs;
use crate::model::{Environment, ProteinResult, ProteinStructure};
use crate::simd::dispatch::BackendRequest;

pub struct Pipeline {
    backend: BackendRequest,
    verbose: bool,
}

impl Pipeline {
    pub fn new(args: &AnalyzeArgs) -> Result<Self> {
        let backend: BackendRequest = args.backend.into();
        if let Err(err) = rayon::ThreadPoolBuilder::new()
            .num_threads(args.threads)
            .build_global()
        {
            eprintln!(
                "warning: could not set rayon thread count to {}: {err}",
                args.threads
            );
        }
        Ok(Self {
            backend,
            verbose: args.verbose,
        })
    }

    pub fn run(&self, args: AnalyzeArgs) -> Result<()> {
        let env = Environment {
            ph: args.ph,
            ros: args.ros.into(),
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

        // Serialise verbose stderr writes across rayon workers.
        let stderr_guard = Mutex::new(());
        let backend = self.backend;
        let verbose = self.verbose;

        let results: Vec<ProteinResult> = inputs
            .into_par_iter()
            .map(|protein| {
                let t1 = Instant::now();
                let id = protein.id.clone();
                let analysis = analyze_one(protein, backend, &env);
                if verbose {
                    let _g = stderr_guard.lock().unwrap_or_else(|e| e.into_inner());
                    let _ = writeln!(io::stderr(), "protein {id}: {:.2?}", t1.elapsed());
                }
                analysis
            })
            .collect();

        stage9_output::write_output(results, env, args.format, args.out, args.short)?;
        Ok(())
    }
}

pub fn analyze_one(
    protein: ProteinStructure,
    backend: BackendRequest,
    env: &Environment,
) -> ProteinResult {
    let normalized = stage1_normalize::run(protein);
    let contacts = stage2_contacts::run(&normalized, backend);
    let exposure = stage3_exposure::run(&normalized, &contacts);
    let strain = stage4_strain::run(&normalized, &contacts);
    let ph = stage5_ph_electrostatics::run(&normalized, &contacts, &exposure, env.ph);
    let ros = stage6_ros::run(&normalized, &exposure, env.ros);
    let temp = stage7_temp::run(&exposure, env.temp_c);
    stage8_score::run(
        &normalized,
        &contacts,
        &exposure,
        &strain,
        &ph,
        &ros,
        &temp,
        env,
    )
}

#[inline]
pub fn clamp01(value: f32) -> f32 {
    value.clamp(0.0, 1.0)
}
