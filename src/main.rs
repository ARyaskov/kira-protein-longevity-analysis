use anyhow::Result;
use clap::Parser;

use kira_protein_longevity_analysis::cli::{Cli, Commands};
use kira_protein_longevity_analysis::pipeline::Pipeline;

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.command {
        Commands::Analyze(args) => {
            let pipeline = Pipeline::new(args.clone())?;
            pipeline.run(args)
        }
        Commands::Version => {
            println!("{} {}", env!("CARGO_PKG_NAME"), env!("CARGO_PKG_VERSION"));
            Ok(())
        }
    }
}
