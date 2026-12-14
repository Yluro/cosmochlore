use crate::csom::types::{Centering, CsomError, CsomSettings, OptimiserSettings};
use clap::{Args, Parser, Subcommand};
use nalgebra::Vector3;

/// Parses the `--center` value as a 1-based atom position, rejecting 0.
fn parse_center_position(s: &str) -> Result<usize, String> {
    match s.parse::<usize>() {
        Ok(0) => Err("center position must be 1 or greater".to_string()),
        Ok(n) => Ok(n),
        Err(_) => Err(format!("'{s}' is not a valid position")),
    }
}

#[derive(Parser, Debug)]
#[clap(name = "cosmochlore", about = env!("CARGO_PKG_DESCRIPTION"), author = env!("CARGO_PKG_AUTHORS"), version = env!("CARGO_PKG_VERSION"))]
pub struct Cli {
    #[clap(subcommand)]
    pub command: Command,

    /// Suppress all stdout output (banner, tables, progress messages). Errors still go to stderr.
    #[clap(short = 's', long = "silent")]
    pub silent: bool,
}

#[derive(Subcommand, Debug)]
pub enum Command {
    /// Continuous Shape Measures
    Cshm(CshmArgs),
    /// Continuous Symmetry Operation Measures
    Csom(CsomArgs),
    /// Octahedral Distortion Analysis
    Odis(OdisArgs),
    /// Geometry Indices for four-, five-, six- and eight-coordinate centres (tau4, tau4', tau5, tau6, tau6', tau8, tau8')
    Gidx(GidxArgs),
    /// Print the GPL-3.0 terms and conditions, or only its warranty disclaimer (w)
    License(LicenseArgs),
}

#[derive(Args, Debug)]
pub struct CshmArgs {
    /// Path or name of the .xyz file containing the atom labels and coordinates of the problem shape.
    pub name: String,

    /// Treat the problem shape as a non-centered.
    #[arg(short = 'n', long = "nc")]
    pub not_centered: bool,

    /// Position (1-based) of the atom in the .xyz table that is the centre of the structure.
    /// Cannot be used together with --nc. Defaults to the first atom (position 1) when omitted.
    #[arg(short = 'c', long = "center", conflicts_with = "not_centered", value_parser = parse_center_position)]
    pub center: Option<usize>,

    /// Indices of the standard reference shapes to compare the problem shape to as found in the user manual.
    #[arg(short = 's', long = "sh", num_args = 1..)]
    pub shapes: Option<Vec<usize>>,

    /// Name or path of YAML files containing user-defined reference shapes to compare the problem shape to.
    #[arg(short = 'r', long = "ref", num_args = 1..)]
    pub user_shapes: Option<Vec<String>>,

    /// Write the output table to a .csv file.
    #[arg(short = 't', long = "table")]
    pub table: bool,

    /// Write a reconstructed version of the idealised polyhedra to a .xyz file.
    #[arg(short = 'i', long = "ideal")]
    pub ideal: bool,

    /// Easter-egg
    #[arg(short = 'C', long = "crab", hide = true)]
    pub crab: bool,
}

#[derive(Args, Debug)]
pub struct CsomArgs {
    /// Path or name of the .xyz file containing the atom labels and coordinates of the problem shape.
    pub name: String,

    /// Treat the structure as non-centered
    #[arg(short = 'n', long = "nc")]
    pub not_centered: bool,

    /// Position (1-based) of the atom in the .xyz table that is the centre of the structure.
    /// Cannot be used together with --nc. Defaults to the first atom (position 1) when omitted.
    #[arg(short = 'c', long = "center", conflicts_with = "not_centered", value_parser = parse_center_position)]
    pub center: Option<usize>,

    /// Point groups to measure in Schoenflies notation. If omitted, every supported point
    /// group is analysed.
    #[arg(short = 'p', long = "pg", num_args = 1..)]
    pub point_groups: Option<Vec<String>>,

    /// Centering mode. A centering vector is required if manual is passed.
    #[arg(short = 'm', long = "mode", value_enum, default_value = "auto")]
    pub centering_mode: CenteringMode,

    /// Centering vector for manual centering.
    #[arg(short = 'u', long = "vector", num_args = 3, required_if_eq("centering_mode", "manual"),
    value_names = ["X", "Y", "Z"])]
    pub vector: Option<Vec<f64>>,

    /// Write per-operation deviation details (name, matrix, deviation, atom pairing) to a .csv
    /// file for each point group analysed.
    #[arg(short = 'd', long = "details")]
    pub details: bool,

    /// Write the summary output table (point group, deviation, rotation matrix) to a .csv file.
    #[arg(short = 't', long = "table")]
    pub table: bool,

    /// Write the minimum deviation operated coordinates to .xyz file.
    #[arg(short = 'o', long = "operated")]
    pub operated: bool,

    /// Ignore atom types when searching for the best atom-to-atom permutation.
    #[arg(short = 'g', long = "ignore")]
    pub ignore_labels: bool,

    /// Number of starting candidate symmetry-axis directions.
    /// It is recommended not to change this parameter.
    #[arg(
        short = 's',
        long = "seeds",
        default_value_t = OptimiserSettings::default().seeds,
        value_name = "N_seeds"
    )]
    pub seeds: usize,

    /// Maximum number of iterations for Nelder-Mead optimization of the z-axis.
    /// It is recommended not to change this parameter.
    #[arg(
        short = 'i',
        long = "iterations",
        default_value_t = OptimiserSettings::default().iterations,
        value_name = "N_iter"
    )]
    pub iterations: usize,

    /// Tolerance of the Nelder-Mead optimization for finding optimal value.
    /// It is recommended not to change this parameter.
    #[arg(
        short = 'T',
        long = "tolerance",
        default_value_t = OptimiserSettings::default().tolerance,
        value_name = "TOLERANCE"
    )]
    pub tolerance: f64,
}

/// `csom --mode`; `Manual` takes its point from `--vector`.
#[derive(Debug, Clone, clap::ValueEnum)]
pub enum CenteringMode {
    Auto,
    First,
    Centroid,
    Manual,
}

impl CsomArgs {
    /// The calculation settings given on the command line.
    pub fn settings(&self) -> Result<CsomSettings, CsomError> {
        let centering = match self.centering_mode {
            CenteringMode::Auto => Centering::Auto,
            CenteringMode::First => Centering::First,
            CenteringMode::Centroid => Centering::Centroid,
            CenteringMode::Manual => match self.vector.as_deref() {
                Some(&[x, y, z]) => Centering::Manual(Vector3::new(x, y, z)),
                _ => return Err(CsomError::MissingVector),
            },
        };
        Ok(CsomSettings {
            centering,
            search: OptimiserSettings {
                seeds: self.seeds,
                iterations: self.iterations,
                tolerance: self.tolerance,
            },
            ignore_labels: self.ignore_labels,
            operations: self.details || self.operated,
        })
    }
}

#[derive(Args, Debug)]
pub struct OdisArgs {
    /// Path or name of the .xyz file containing the atom labels and coordinates of the problem shape.
    pub name: String,

    /// Position (1-based) of the atom in the .xyz table that is the centre of the structure.
    /// Defaults to the first atom (position 1) when omitted.
    #[arg(short = 'c', long = "center", value_parser = parse_center_position)]
    pub center: Option<usize>,

    /// Full analysis of the octahedron. Including CShM and CSoM values.
    #[arg(short = 'f', long = "full")]
    pub full: bool,

    /// Write the output table to a .csv file.
    #[arg(short = 't', long = "table")]
    pub table: bool,
}

#[derive(Args, Debug)]
pub struct LicenseArgs {
    /// Part of the licence to print. terms and conditions (sections 0-17) when omitted.
    #[arg(value_enum)]
    pub part: Option<LicensePart>,
}

/// `license w`, the GPL's `show w`; a bare `license` is its `show c`.
#[derive(Debug, Clone, Copy, clap::ValueEnum)]
pub enum LicensePart {
    /// Disclaimer of warranty and limitation of liability (sections 15-17).
    W,
}

#[derive(Args, Debug)]
pub struct GidxArgs {
    /// Path or name of the .xyz file containing the atom labels and coordinates of the problem shape.
    pub name: String,

    /// Position (1-based) of the atom in the .xyz table that is the centre of the structure.
    /// Defaults to the first atom (position 1) when omitted.
    #[arg(short = 'c', long = "center", value_parser = parse_center_position)]
    pub center: Option<usize>,

    /// Write the output table to a .csv file.
    #[arg(short = 't', long = "table")]
    pub table: bool,
}
