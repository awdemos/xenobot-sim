# Verified mirror of `src/evolution.rs` (genetic operators)

This directory contains a standalone [Verus](https://github.com/verus-lang/verus) mirror of the
genetic operators in `src/evolution.rs` of xenobot-sim. The crate itself cannot be built in this
environment (its `Cargo.toml` depends on OxiPhysics crates at the absolute path `/tmp/oxiphysics`,
which is absent), so the operators' pure index/shape logic is mirrored here and verified
independently of the rest of the project.

## How to verify

```bash
/var/home/a/verus-bin/verus verus/evolution.rs
```

Expected result: `verification results:: 44 verified, 0 errors` (exit 0).
If a proof needs more solver budget: add `--rlimit 60`.

## What is proved (for ALL inputs, i.e. every possible RNG outcome)

1. **Genome length preservation** — `crossover` and all five mutation operators
   (`grow_region`, `shrink_region`, `swap_material_block`, `enforce_symmetry`,
   `single_voxel_mutate`) return/leave a genome with exactly the same
   `morphology.voxels.len()` and the same `dims` as the input
   (evolution.rs:238-285, 363-602).
2. **Gene bounds** — assuming the input genome contains only the documented gene values
   (empty voxel, or one of the canonical materials `passive`, `cardiac_muscle`, `skin`
   from `src/types.rs:26-63`), every mutation operator keeps every gene in that range.
   Mutation writes only: `cardiac_muscle`/`skin` (grow), `None` (shrink, single toggle),
   one of the three canonical materials (swap), or a copy of an existing gene
   (enforce_symmetry).
3. **Tournament selection** — `select_parent` always returns a valid population member:
   the returned index is one of the tournament draws and is `< population.len()`
   (evolution.rs:221-236).

Bonus invariant carried through all proofs: well-formedness
(`voxels.len() == dims[0]*dims[1]*dims[2]`, dims fit in `isize`) is preserved, so every
index computed with `VoxelMorphology::index` (types.rs:83) stays in bounds — the operators
never panic on indexing and never go out of bounds.

## Correspondence to the original sources

| Mirror item | Original |
|---|---|
| `MaterialType`, `Material`, `gene_canonical` | `src/types.rs:7-63` |
| `VoxelMorphology::{wf, coords_in_bounds, set, index}` | `src/types.rs:67-100` |
| `XenobotBody` | `src/types.rs:103` |
| `grow_region` / `expand_grow` | `evolution.rs:363-441` |
| `shrink_region` / `expand_shrink` | `evolution.rs:443-524` |
| `swap_material_block` / `expand_swap` | `evolution.rs:526-580` |
| `enforce_symmetry` | `evolution.rs:582-594` |
| `single_voxel_mutate` | `evolution.rs:596-602` |
| `crossover` (graft + blend branches) | `evolution.rs:238-285` |
| `select_parent` | `evolution.rs:221-236` |

`find_connected_components` (evolution.rs:287-342) is not mirrored: it only reads the
morphology and emits tuples whose coordinates satisfy the same bounds its scan loops
enforce, so the mirror takes a component as a parameter with those bounds as a
precondition.

**Drift risk**: if `src/evolution.rs` or `src/types.rs` change, this mirror must be
updated by hand; the verifier does not check that the mirror and the original stay in sync.

## Modeling abstractions and deviations

- **Randomness as parameters**: every `rand` draw is an explicit parameter
  (`start`, `size`, `material`, `use_graft`, `graft_offset`, `take`, `first`, `rest`).
  Properties are proved for all parameter values, which implies them for any RNG
  behavior. Notably the per-voxel blend condition `rng.gen::<f64>() > p`
  (evolution.rs:275) is abstracted as one boolean per voxel (`take`); since the
  probability `p` depends only on position and blend center, all possible outcomes —
  any blend center included — are subsumed.
- **Floats are opaque**: `Material`'s `f64` fields are dropped (only `material_type`
  matters for the proved properties), and fitness scores are modeled as `i64`, a total
  order like the `>` comparison on the original's f64 scalar
  (`mo.scalar(..) + novelty_weight * mo.novelty`, evolution.rs:225-230). The
  selection property (index in bounds) is independent of the score arithmetic.
- **Worklist model**: the original's `VecDeque::pop_front` + `HashSet` (grown/removed/
  changed) are modeled by a `Vec` with a read index `head` plus a `Vec<bool>` visited
  array. The set-size checks (`grown.len() >= size`, evolution.rs:417/496/553) become
  `queue.len() >= size`, which is exact because every enqueue happens at most once and
  both counts include the start cell. FIFO order is preserved, so observable behavior
  is identical. The 27-neighbor flood-fill block, duplicated three times in the
  original, is extracted into `expand_{grow,shrink,swap}` helpers with identical
  semantics.
- **Loop-entry condition**: the original checks `grown.len() >= size` after popping
  and breaks; the mirror checks `queue.len() < size` in the loop condition. The
  original pops one extra cell before breaking, which has no observable effect.
- **`dims >= 1` required for `crossover`**: in the equal-dims case the original panics
  on an empty `gen_range` (evolution.rs:252-265) when a dimension is 0, and a
  zero-dimension parent1 genome is degenerate (its voxel vector is empty) in any case.
  The graft branch of the original would also panic for `dims[i] == 1`
  (`gen_range(0..dims[i].saturating_sub(1))` is `gen_range(0..0)` there); the mirror
  requires `dims >= 1` and proves the property for all offsets.
- **Wrapping offset arithmetic**: the graft offsets are added with `wrapping_add`
  (matching release-mode semantics) before clamping; the clamp bounds the coordinate
  into `[0, dim-1]` for every possible offset, which is what the proof needs.
- **`XenobotBody.name` and `Individual.fitness` bookkeeping** (`mutate` clears them,
  evolution.rs:358-360) are omitted: they do not affect the genome properties.
