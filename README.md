# kira-protein-longevity-analysis

Rust CLI tool for physics-informed protein robustness and fragility analysis under environmental conditions (pH, oxidative stress, temperature).

## Installation

Install from crates.io (Rust 1.91+ / Windows / Linux / MacOS):

```bash
cargo install kira-protein-longevity-analysis
```

Or

Build from source (Rust 1.91+):

```bash
cargo build --release
```

## Usage

```bash
kira-protein-longevity-analysis analyze --input <file_or_dir> --ph 5.8 --ros high --temp-c 39
```

Options:
- `--input <file_or_dir>`: structure file or directory of `.cif/.mmcif/.pdb`
- `--fasta <file>`: optional FASTA (currently unused)
- `--ph <float>`: environment pH (default 7.4)
- `--ros <low|normal|high>`: oxidative stress level (default normal)
- `--temp-c <float>`: temperature in C (default 37.0)
- `--threads <usize>`: worker threads (default: num_cpus)
- `--backend <scalar|simd>`: SIMD backend selection
- `--format <json|tsv>`: output format (default json)
- `--out <file>`: output file (stdout if omitted)
- `--short`: reduce output payload
- `--verbose`: per-stage timing info

## Notes
- Heuristic scoring only (no MD or Rosetta).
- Deterministic output for the same inputs.


## Test data provenance

This directory contains protein structure files (pdb & cif) obtained from the
Protein Data Bank (PDB, https://www.rcsb.org).

PDB data are in the public domain (CC0 1.0).
Original authors retain attribution for experimental determination.

These files are included solely for testing and benchmarking purposes.