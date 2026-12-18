mod cli;
mod cshm;
mod csom;
mod data;
mod error;
pub mod geometry;
mod gidx;
mod labels;
mod matching;
// Only `matching::belts` uses it, which is tests-only for now.
#[cfg(test)]
mod math;
mod odis;
mod out;
mod sampling;
mod xyz;
mod yaml;

use crate::cli::{Cli, Command};
use crate::error::Error;
use clap::Parser;
use std::time::Instant;

fn main() {
    let start = Instant::now();
    let cli = Cli::parse();
    // `license` prints only the licence text.
    let quiet = cli.silent || matches!(cli.command, Command::License(_));
    out::banner(quiet);
    if let Err(err) = dispatch(cli.command, cli.silent) {
        eprintln!("Error: {err}");
        std::process::exit(1);
    }
    out::finished(start.elapsed(), quiet);
}

/// Runs one subcommand and hands its result to `out`.
fn dispatch(command: Command, silent: bool) -> Result<(), Error> {
    match command {
        Command::Cshm(args) => Ok(out::cshm(&cshm::run(&args)?, &args, silent)?),
        Command::Csom(args) => Ok(out::csom(&csom::run(&args)?, &args, silent)?),
        Command::Odis(args) => Ok(out::odis(&odis::run(&args)?, &args, silent)?),
        Command::Gidx(args) => Ok(out::gidx(&gidx::run(&args)?, &args, silent)?),
        Command::License(args) => Ok(out::license(&args, silent)?),
    }
}
