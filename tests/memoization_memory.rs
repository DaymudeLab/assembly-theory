//! Test memoization cache memory limitation.

use std::{
    fs,
    path::Path,
    sync::{atomic::AtomicUsize, Arc},
};

use byte_unit::Byte;

use assembly_theory::{
    assembly::{recurse_index_search, ParallelMode},
    bounds::Bound,
    canonize::CanonizeMode,
    loader::parse_molfile_str,
    matches::Matches,
    memoize::{Cache, MemoizeMode},
    molecule::Molecule,
    state::State,
};

/// Test that [`index_search`] on the given molecule respects the given memoization cache limit.
fn test_memoization_cache_limit(mol: &Molecule, cache_limit: Byte) {
    // Set up all [`index_search`] data structures.
    let state = State::new(mol);
    let mut cache = Cache::new(
        mol,
        Some(cache_limit),
        MemoizeMode::CanonIndex,
        CanonizeMode::TreeNauty,
    );
    let matches = Matches::new(mol, CanonizeMode::TreeNauty);
    let best_index = Arc::new(AtomicUsize::from(mol.graph().edge_count() - 1));

    // Perform the recursive search.
    recurse_index_search(
        mol,
        &matches,
        &state,
        best_index,
        &[Bound::Int, Bound::MatchableEdges],
        &mut cache,
        ParallelMode::DepthOne,
        None,
        None,
    );

    // Verify that, at the end of the search process, the memoization cache size is at most the
    // user-provided limit.
    assert!(cache.memory_used() <= cache_limit);
}

/// Test memory limitation on phospholipid2.
#[test]
fn phospholipid2_memory() {
    // Load data/stress/phospholipid2.mol.
    let path = Path::new("data").join("stress").join("phospholipid2.mol");
    let molfile = fs::read_to_string(path).expect("Could not read .mol file.");
    let mol = parse_molfile_str(&molfile).expect("Parsing failure.");

    // Typically, phospholipid2 uses ~19.2 MB for its memoization cache. A 10 MB limit should thus
    // be a real limit on the cache size.
    test_memoization_cache_limit(&mol, Byte::parse_str("10 MB", true).unwrap());
}
