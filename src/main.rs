use std::{fs, path::PathBuf};

use anyhow::{bail, Context, Result};
use assembly_theory::{
    assembly::{depth, index_search, ParallelMode},
    bounds::Bound,
    canonize::CanonizeMode,
    kernels::KernelMode,
    loader::parse_molfile_str,
    memoize::MemoizeMode,
};
use clap::{Args, Parser};

#[derive(Parser, Debug)]
#[command(version, about, long_about = None)]
struct Cli {
    /// Path to .mol file to compute the assembly index for.
    molpath: PathBuf,

    /// Print molecule graph information, skipping assembly index calculation.
    #[arg(long)]
    molinfo: bool,

    /// Calculate and print the molecule's assembly depth.
    #[arg(long)]
    depth: bool,

    /// Print the molecule's assembly index, number of matches (pairs of edge-disjoint, isomorphic,
    /// connected subgraphs), number of states searched, and (if `--pathways` is given) molecule
    /// graph information and assembly pathways.
    #[arg(long)]
    verbose: bool,

    /// Timeout duration in milliseconds after which search is stopped and the
    /// best assembly index found so far is returned, or `None` (default) if
    /// search is run until the true assembly index is found.
    #[arg(long)]
    timeout: Option<u64>,

    /// Algorithm for graph canonization.
    #[arg(long, value_enum, default_value_t = CanonizeMode::TreeNauty)]
    canonize: CanonizeMode,

    /// Parallelism strategy for the search phase. When parallelism is enabled, the number of
    /// states searched (visible with `--verbose`) and the minimum assembly pathways reconstructed
    /// (obtained with `--pathways`) are nondeterministic.
    #[arg(long, value_enum, default_value_t = ParallelMode::DepthOne)]
    parallel: ParallelMode,

    /// Strategy for memoizing assembly states in the search phase.
    #[arg(long, value_enum, default_value_t = MemoizeMode::CanonIndex)]
    memoize: MemoizeMode,

    /// Bounding strategies to apply in the search phase.
    #[command(flatten)]
    boundsgroup: Option<BoundsGroup>,

    /// Strategy for performing graph kernelization during the search phase.
    #[arg(long, value_enum, default_value_t = KernelMode::None)]
    kernel: KernelMode,

    /// Maximum number of minimum assembly pathways to reconstruct, or `None` (default) to disable
    /// pathway reconstruction. Set this option to 0 to reconstruct all minimum assembly pathways
    /// found during search. If not `None`, output will automatically use `--verbose` formatting.
    /// If search times out (see `--timeout`), then pathways corresponding to the minimum assembly
    /// index found so far are returned. Reconstructing minimum assembly pathways incurs a 5-20%
    /// runtime overhead; disable for faster assembly index calculation.
    #[arg(long)]
    pathways: Option<usize>,

    /// Limits the size of the memoization cache in MB. Omit (passes `None`) for no limit. This
    /// parameter only limits the size of the cache; the total memory used by the program can grow
    /// unbounded past the provided limit. The cache is the most memory-heavy part of the program,
    /// so adding a small amount of headroom can limit the total memory usage in most cases.
    #[arg(long)]
    cache_limit: Option<usize>,
}

#[derive(Args, Debug)]
#[group(required = false, multiple = false)]
struct BoundsGroup {
    /// Do not use any bounding strategy during the search phase.
    #[arg(long)]
    no_bounds: bool,

    /// Apply the specified bounding strategies during the search phase.
    #[arg(long, num_args = 1..)]
    bounds: Vec<Bound>,
}

fn main() -> Result<()> {
    // Parse command line arguments.
    let cli = Cli::parse();

    // Load the .mol file as a molecule::Molecule.
    let molfile = fs::read_to_string(&cli.molpath).context("Cannot read input file.")?;
    let mol = parse_molfile_str(&molfile).context("Cannot parse molfile.")?;
    if mol.is_malformed() {
        bail!("Bad input! Molecule has self-loops or multi-edges.")
    }

    // If --molinfo is set, print molecule graph and exit.
    if cli.molinfo {
        println!("{}", mol.info());
        return Ok(());
    }

    // If --depth is set, calculate and print assembly depth and exit.
    if cli.depth {
        println!("{}", depth(&mol));
        return Ok(());
    }

    // Handle bounding strategy CLI arguments.
    let boundlist: &[Bound] = match cli.boundsgroup {
        // By default, use a combination of the integer and vector bounds.
        None => &[Bound::Int, Bound::MatchableEdges],
        // If --no-bounds is set, do not use any bounds.
        Some(BoundsGroup {
            no_bounds: true, ..
        }) => &[],
        // Otherwise, use the bounds that were specified.
        Some(BoundsGroup {
            no_bounds: false,
            bounds,
        }) => &bounds.clone(),
    };

    // Call index calculation with all the various options.
    let (index, num_matches, states_searched, pathways, timed_out) = index_search(
        &mol,
        cli.timeout,
        cli.canonize,
        cli.parallel,
        cli.memoize,
        cli.kernel,
        boundlist,
        cli.pathways,
        cli.cache_limit,
    );

    // Format the assembly index, marking it as an upper bound if search timed out.
    let index_str = if timed_out {
        format!("<= {index} (timed out)")
    } else {
        format!("{index}")
    };

    // Print final output depending on --verbose and --pathways.
    if cli.verbose || cli.pathways.is_some() {
        println!("Assembly Index:  {index_str}");
        println!("Matches:         {num_matches}");
        println!("States Searched: {states_searched}");
        if cli.pathways.is_some() {
            println!("Pathways Found:  {}", pathways.len());
            println!("\nMolecule Graph: {}", mol.info());
            for (i, pathway) in pathways.iter().enumerate() {
                println!("Pathway {i}: {pathway}");
            }
        }
    } else {
        println!("{index_str}");
    }

    Ok(())
}
