//! Memoize assembly states to avoid redundant recursive search.

use std::sync::{
    atomic::{AtomicUsize, Ordering::Relaxed},
    Arc,
};

use bit_set::BitSet;
use clap::ValueEnum;
use dashmap::DashMap;
use quick_cache::{
    sync::{Cache as QuickCache, DefaultLifecycle, EntryAction, EntryResult},
    DefaultHashBuilder, OptionsBuilder, Weighter,
};

use crate::{
    canonize::{canonize, CanonizeMode, Labeling},
    molecule::Molecule,
    state::State,
};

/// Strategy for memoizing assembly states in the search phase.
#[derive(Debug, Copy, Clone, PartialEq, Eq, PartialOrd, Ord, ValueEnum)]
pub enum MemoizeMode {
    /// Do not use memoization.
    None,
    /// Cache states by fragments' canonical labelings, allowing isomorphic
    /// assembly states to hash to the same value.
    CanonIndex,
}

/// Weighting schemes for the memoization cache.
#[derive(Clone, Copy)]
enum WeightMode {
    /// Assign all items zero weight, rendering them permanent.
    Zero,
    /// Weight items by their total bytes (cache overhead + allocated heap memory).
    Bytes,
}

/// The estimated cache overhead per item in bytes follows from
/// <https://docs.rs/quick_cache/latest/quick_cache/#approximate-memory-usage>.
const ITEM_OVERHEAD: usize = (size_of::<Vec<usize>>() + size_of::<(usize, Vec<usize>)>() + 21) * 3;

impl Weighter<Vec<usize>, (usize, Vec<usize>)> for WeightMode {
    fn weight(&self, key: &Vec<usize>, val: &(usize, Vec<usize>)) -> u64 {
        match self {
            Self::Zero => 0,
            Self::Bytes => {
                let key_heap = size_of::<usize>() * key.capacity();
                let val_heap = size_of::<usize>() * val.1.capacity();
                (key_heap + val_heap + ITEM_OVERHEAD) as u64
            }
        }
    }
}

/// Struct for the memoization cache.
#[derive(Clone)]
pub struct Cache {
    /// Memoization mode.
    memoize_mode: MemoizeMode,
    /// Canonization mode; only used with [`MemoizeMode::CanonIndex`].
    canonize_mode: CanonizeMode,
    /// A parallel-aware cache mapping keys (lists of usize canonical IDs) to
    /// their assembly index upper bounds and match removal order.
    #[allow(clippy::type_complexity)]
    cache: Arc<QuickCache<Vec<usize>, (usize, Vec<usize>), WeightMode>>,
    /// A parallel-aware map from canonical labelings to canonical IDs. Lists
    /// of these IDs are used as memoization cache keys since usizes are much
    /// faster to hash than canonical labelings.
    labeling_to_id: Arc<DashMap<Labeling, usize>>,
    /// A parallel-aware map from fragments to canonical IDs. Two fragments
    /// have the same canonical ID iff they are isomorphic.
    fragment_to_id: Arc<DashMap<BitSet, usize>>,
    /// A parallel-aware counter for assigning a unique ID to the next unique
    /// canonical labeling seen.
    next_id: Arc<AtomicUsize>,
}

impl Cache {
    /// Construct a new [`Cache`] with the specified memory limit in MB (10^6 bytes) and modes.
    pub fn new(
        mol: &Molecule,
        cache_limit: Option<usize>,
        memoize_mode: MemoizeMode,
        canonize_mode: CanonizeMode,
    ) -> Self {
        // Upper bound the size of a single item in bytes. Besides its overhead, each item uses
        // heap memory for its two `Vec<usize>`s: its remaining and removed fragments. These two
        // lists are disjoint and their summed length is never more than half the number of edges
        // in the graph, since each fragment is at least size two.
        let max_item_bytes = ITEM_OVERHEAD + size_of::<usize>() * mol.graph().edge_count() / 2;

        // Set up a cache whose item weights depend on whether a size limit was given.
        let cache = if let Some(mem_limit_mb) = cache_limit {
            let mem_limit_bytes: u64 = mem_limit_mb as u64 * 1_000_000;
            QuickCache::with_weighter(
                (mem_limit_bytes / (max_item_bytes as u64)) as usize,
                mem_limit_bytes,
                WeightMode::Bytes,
            )
        } else {
            // Create an unbounded cache where every item is permanent (zero weight) and there are
            // no ghost allocations (since there are no non-resident keys).
            QuickCache::with_options(
                OptionsBuilder::new()
                    .estimated_items_capacity((u64::MAX / (max_item_bytes as u64)) as usize)
                    .weight_capacity(u64::MAX)
                    .ghost_allocation(0.0)
                    .build()
                    .unwrap(),
                WeightMode::Zero,
                DefaultHashBuilder::default(),
                DefaultLifecycle::default(),
            )
        };

        Self {
            memoize_mode,
            canonize_mode,
            cache: Arc::new(cache),
            labeling_to_id: Arc::new(DashMap::<Labeling, usize>::new()),
            fragment_to_id: Arc::new(DashMap::<BitSet, usize>::new()),
            next_id: Arc::new(AtomicUsize::from(0)),
        }
    }

    /// Create a memoization cache key for the given assembly state.
    ///
    /// If using [`MemoizeMode::CanonIndex`], keys are sorted lists of
    /// canonical IDs.
    fn key(&mut self, mol: &Molecule, state: &State) -> Option<Vec<usize>> {
        match self.memoize_mode {
            MemoizeMode::None => None,
            MemoizeMode::CanonIndex => {
                let mut fragment_ids: Vec<usize> = state
                    .fragments()
                    .iter()
                    .map(|fragment| self.canonical_id(mol, fragment))
                    .collect();
                fragment_ids.sort();

                Some(fragment_ids)
            }
        }
    }

    /// Obtain the canonical ID of the given fragment, canonizing it using the
    /// specified [`CanonizeMode`] if this has not already been done.
    fn canonical_id(&mut self, mol: &Molecule, fragment: &BitSet) -> usize {
        if let Some(id) = self.fragment_to_id.get(fragment) {
            *id
        } else {
            let labeling = canonize(mol, fragment, self.canonize_mode);
            if let Some(id) = self.labeling_to_id.get(&labeling) {
                self.fragment_to_id.insert(fragment.clone(), *id);
                *id
            } else {
                let id = self.next_id.fetch_add(1, Relaxed);
                self.fragment_to_id.insert(fragment.clone(), id);
                self.labeling_to_id.insert(labeling, id);
                id
            }
        }
    }

    /// Return `true` iff memoization is enabled and this assembly state is
    /// preempted by a cached assembly state. See
    /// <https://github.com/DaymudeLab/assembly-theory/pull/95> for details.
    pub fn memoize_state(&mut self, mol: &Molecule, state: &State) -> bool {
        let state_index = state.index();
        let removal_order = state.removal_order();
        let mut result = false;

        // If memoization is enabled, get this assembly state's cache key.
        if let Some(cache_key) = self.key(mol, state) {
            // Do all of the following atomically: Access the cache entry. If the entry exists and,
            // compared to this assembly state, has an equal or better index upper bound and an
            // equal or earlier removal order, the cached entry preempts the state (return `true`).
            // Otherwise, cache this state's values and return `false`.
            match self.cache.entry(&cache_key, None, |_, val| {
                if val.0 <= state_index && val.1 <= *removal_order {
                    result = true;
                    EntryAction::Retain(())
                } else {
                    EntryAction::ReplaceWithGuard
                }
            }) {
                EntryResult::Vacant(guard) => {
                    guard.insert((state_index, removal_order.clone())).unwrap();
                }
                EntryResult::Replaced(guard, _) => {
                    guard.insert((state_index, removal_order.clone())).unwrap();
                }
                _ => {}
            };
        }

        result
    }

    /// Return the total memory used by the memoization cache in bytes.
    ///
    /// This includes both the memoization cache's data structures and the heap-allocated memory
    /// for key/value data. This *does not* include the other data structures in the [`Cache`],
    /// like the mapping of labelings or fragments to canonical IDs.
    pub fn memory_used(&self) -> usize {
        // Get the memory used (in bytes) by the cache's linked lists of value entries and the hash
        // table of keys to entry lists.
        let cache_memory = self.cache.memory_used();
        let mut memory_used = cache_memory.entries + cache_memory.map;

        // Add the heap-allocated memory used by the key/value `Vec`s. Each of these `Vec`'s length
        // and capacity should be equal, but capacity reflects the actual heap allocation.
        memory_used += self
            .cache
            .iter()
            .map(|(key, val)| size_of::<usize>() * (key.capacity() + val.1.capacity()))
            .sum::<usize>();

        memory_used
    }
}
