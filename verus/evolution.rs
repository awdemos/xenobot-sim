//! Standalone Verus mirror of the genetic operators in `src/evolution.rs` (xenobot-sim).
//!
//! This file mirrors the pure index/shape logic of the evolutionary operators so that
//! the following properties are verified for ALL inputs (all RNG outcomes):
//!
//!   1. Genome length preservation: `crossover` and every mutation operator keep
//!      `morphology.voxels.len()` (and `dims`) unchanged
//!      (evolution.rs:238-285, 344-361).
//!   2. Gene bounds: every mutation operator keeps each gene (voxel) inside the
//!      documented valid range {empty} U {passive, cardiac_muscle, skin}, provided the
//!      input genome is in range (types.rs:26-63, evolution.rs:363-602).
//!   3. Tournament selection always selects a member of the population
//!      (returned index < population length) (evolution.rs:221-236).
//!
//! Modeling notes (see verus/README.md for the full list):
//! - RNG outcomes are abstracted as explicit parameters; properties are proved for
//!   ALL of their values, which implies the property for any `rand` behavior.
//! - `f64` material fields and fitness scores are abstracted: Material carries only
//!   `material_type`; fitness scores are modeled as `i64` (a total order, like the
//!   `>` comparison on f64 in the original).
//! - The FIFO worklists (`VecDeque` + `HashSet` in the original) are modeled by a
//!   `Vec` plus a read index (`head`) and a `Vec<bool>` visited array; `grown.len()`
//!   equals the total number of pushes, i.e. `queue.len()` in this model. FIFO order
//!   is preserved, so observable behavior is identical.
//! - Facts about `&`-reference parameters are not automatically carried into loop
//!   bodies by this Verus build, so the loop invariants below pin every such fact
//!   the body needs (the state is never mutated through the shared references).

use vstd::prelude::*;

verus! {

// ==================== Mirrors of src/types.rs ====================

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum MaterialType { // src/types.rs:7
    Passive,
    CardiacMuscle,
    Skin,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Material { // src/types.rs:14 (float fields opaque for verification)
    pub material_type: MaterialType,
}

impl Material {
    pub fn passive() -> Material { // src/types.rs:26
        Material { material_type: MaterialType::Passive }
    }

    pub fn cardiac_muscle() -> Material { // src/types.rs:39
        Material { material_type: MaterialType::CardiacMuscle }
    }

    pub fn skin() -> Material { // src/types.rs:52
        Material { material_type: MaterialType::Skin }
    }
}

/// The documented valid range for a gene (voxel): empty, or one of the three
/// canonical materials constructible in src/types.rs.
pub open spec fn gene_canonical(v: Option<Material>) -> bool {
    match v {
        None => true,
        Some(m) => m.material_type == MaterialType::Passive
            || m.material_type == MaterialType::CardiacMuscle
            || m.material_type == MaterialType::Skin,
    }
}

pub struct VoxelMorphology { // src/types.rs:67
    pub dims: [usize; 3],
    pub voxels: Vec<Option<Material>>,
}

pub struct XenobotBody { // src/types.rs:103 (name field omitted; irrelevant to the genome)
    pub morphology: VoxelMorphology,
}

impl VoxelMorphology {
    /// Well-formedness: the voxel vector is exactly the product of the dimensions,
    /// and each dimension fits in isize (so the neighbor arithmetic in the
    /// operators, which the original performs in isize, is exact).
    pub open spec fn wf(&self) -> bool {
        &&& self.voxels.len() == self.dims[0] * self.dims[1] * self.dims[2]
        &&& self.dims[0] <= isize::MAX as usize
        &&& self.dims[1] <= isize::MAX as usize
        &&& self.dims[2] <= isize::MAX as usize
    }

    pub open spec fn coords_in_bounds(&self, x: usize, y: usize, z: usize) -> bool {
        x < self.dims[0] && y < self.dims[1] && z < self.dims[2]
    }

    pub fn set(&mut self, x: usize, y: usize, z: usize, material: Material) // src/types.rs:87
        requires
            self.wf(),
            self.coords_in_bounds(x, y, z),
        ensures
            final(self).wf(),
            final(self).dims == old(self).dims,
            final(self).voxels.len() == old(self).voxels.len(),
    {
        let idx = self.index(x, y, z);
        self.voxels[idx] = Some(material);
    }

    pub fn index(&self, x: usize, y: usize, z: usize) -> (r: usize) // src/types.rs:83
        requires
            self.wf(),
            self.coords_in_bounds(x, y, z),
        ensures
            r < self.voxels.len(),
    {
        proof {
            let d0 = self.dims[0] as int;
            let d1 = self.dims[1] as int;
            let d2 = self.dims[2] as int;
            let n = self.voxels.len() as int;
            assert((y as int) + d1 * (z as int) < d1 * d2) by (nonlinear_arith)
                requires
                    (y as int) < d1,
                    (z as int) < d2,
                    0 <= (y as int),
                    0 <= (z as int),
                    0 <= d1,
                    0 <= d2,
            ;
            assert(d1 * d2 <= n) by (nonlinear_arith)
                requires
                    n == d0 * d1 * d2,
                    1 <= d0,
                    0 <= d1,
                    0 <= d2,
            ;
            assert((y as int) + d1 * (z as int) < n);
            assert(d1 * (z as int) < n);
            assert(d0 * (((y as int) + d1 * (z as int)) + 1) <= n) by (nonlinear_arith)
                requires
                    ((y as int) + d1 * (z as int)) < d1 * d2,
                    0 <= d0,
                    d1 * d2 <= n,
                    n == d0 * d1 * d2,
            ;
            assert((x as int) + d0 * ((y as int) + d1 * (z as int)) < n) by (nonlinear_arith)
                requires
                    (x as int) < d0,
                    d0 * (((y as int) + d1 * (z as int)) + 1) <= n,
                    0 <= (x as int),
                    1 <= d0,
            ;
            assert(d0 * ((y as int) + d1 * (z as int)) < n);
        }
        let r = x + self.dims[0] * (y + self.dims[1] * z);
        r
    }
}

// ==================== Shared BFS expansion (mechanically extracted) ====================
//
// The original operators grow/shrink/swap each contain an identical 27-neighbor
// flood-fill block (evolution.rs:420-440, 500-522, 556-578). It is extracted here
// into three helpers with identical semantics; the only difference between them is
// the neighbor eligibility predicate, as in the original.

/// grow_region's expansion (evolution.rs:420-440): enqueue all in-bounds unvisited
/// neighbors. Never touches the genome; only grows `queue` with in-bounds coords.
fn expand_grow(
    m: &mut VoxelMorphology,
    visited: &mut Vec<bool>,
    queue: &mut Vec<(usize, usize, usize)>,
    cx: usize,
    cy: usize,
    cz: usize,
)
    requires
        m.wf(),
        visited.len() == m.voxels.len(),
        forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
        forall|k: int| 0 <= k < queue.len() ==> queue[k].0 < m.dims[0] && queue[k].1 < m.dims[1]
            && queue[k].2 < m.dims[2],
    ensures
        final(m).wf(),
        final(m).dims == old(m).dims,
        final(m).voxels.len() == old(m).voxels.len(),
        forall|i: int| 0 <= i < final(m).voxels.len() ==> gene_canonical(final(m).voxels[i]),
        final(visited).len() == final(m).voxels.len(),
        final(queue).len() >= old(queue).len(),
        forall|k: int| 0 <= k < final(queue).len() ==> final(queue)[k].0 < final(m).dims[0]
            && final(queue)[k].1 < final(m).dims[1] && final(queue)[k].2 < final(m).dims[2],
{
    let entry_len = queue.len();
    for dz in (-1isize)..=1isize
        invariant
            m.wf(),
            m.dims == old(m).dims,
            m.voxels.len() == old(m).voxels.len(),
            forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
            visited.len() == m.voxels.len(),
            queue.len() >= entry_len,
            forall|k: int| 0 <= k < queue.len() ==> queue[k].0 < m.dims[0] && queue[k].1 < m.dims[1]
                && queue[k].2 < m.dims[2],
    {
        for dy in (-1isize)..=1isize
            invariant
                m.wf(),
                m.dims == old(m).dims,
                m.voxels.len() == old(m).voxels.len(),
                forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
                visited.len() == m.voxels.len(),
                queue.len() >= entry_len,
                forall|k: int| 0 <= k < queue.len() ==> queue[k].0 < m.dims[0]
                    && queue[k].1 < m.dims[1] && queue[k].2 < m.dims[2],
        {
            for dx in (-1isize)..=1isize
                invariant
                    m.wf(),
                    m.dims == old(m).dims,
                    m.voxels.len() == old(m).voxels.len(),
                    forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
                    visited.len() == m.voxels.len(),
                    queue.len() >= entry_len,
                    forall|k: int| 0 <= k < queue.len() ==> queue[k].0 < m.dims[0]
                        && queue[k].1 < m.dims[1] && queue[k].2 < m.dims[2],
            {
                if !(dx == 0 && dy == 0 && dz == 0) {
                    let nx = (cx as isize).wrapping_add(dx);
                    let ny = (cy as isize).wrapping_add(dy);
                    let nz = (cz as isize).wrapping_add(dz);
                    if nx >= 0 && nx < m.dims[0] as isize && ny >= 0 && ny < m.dims[1] as isize
                        && nz >= 0 && nz < m.dims[2] as isize
                    {
                        let nxs = nx as usize;
                        let nys = ny as usize;
                        let nzs = nz as usize;
                        assert(nxs < m.dims[0] && nys < m.dims[1] && nzs < m.dims[2]);
                        let nidx = m.index(nxs, nys, nzs);
                        if !visited[nidx] {
                            visited[nidx] = true;
                            queue.push((nxs, nys, nzs));
                        }
                    }
                }
            }
        }
    }
}

/// shrink_region's expansion (evolution.rs:500-522): like `expand_grow`, but a
/// neighbor is only enqueued while it is still occupied (`voxels[nidx].is_some()`).
fn expand_shrink(
    m: &mut VoxelMorphology,
    visited: &mut Vec<bool>,
    queue: &mut Vec<(usize, usize, usize)>,
    cx: usize,
    cy: usize,
    cz: usize,
)
    requires
        m.wf(),
        visited.len() == m.voxels.len(),
        forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
        forall|k: int| 0 <= k < queue.len() ==> queue[k].0 < m.dims[0] && queue[k].1 < m.dims[1]
            && queue[k].2 < m.dims[2],
    ensures
        final(m).wf(),
        final(m).dims == old(m).dims,
        final(m).voxels.len() == old(m).voxels.len(),
        forall|i: int| 0 <= i < final(m).voxels.len() ==> gene_canonical(final(m).voxels[i]),
        final(visited).len() == final(m).voxels.len(),
        final(queue).len() >= old(queue).len(),
        forall|k: int| 0 <= k < final(queue).len() ==> final(queue)[k].0 < final(m).dims[0]
            && final(queue)[k].1 < final(m).dims[1] && final(queue)[k].2 < final(m).dims[2],
{
    let entry_len = queue.len();
    for dz in (-1isize)..=1isize
        invariant
            m.wf(),
            m.dims == old(m).dims,
            m.voxels.len() == old(m).voxels.len(),
            forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
            visited.len() == m.voxels.len(),
            queue.len() >= entry_len,
            forall|k: int| 0 <= k < queue.len() ==> queue[k].0 < m.dims[0] && queue[k].1 < m.dims[1]
                && queue[k].2 < m.dims[2],
    {
        for dy in (-1isize)..=1isize
            invariant
                m.wf(),
                m.dims == old(m).dims,
                m.voxels.len() == old(m).voxels.len(),
                forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
                visited.len() == m.voxels.len(),
                queue.len() >= entry_len,
                forall|k: int| 0 <= k < queue.len() ==> queue[k].0 < m.dims[0]
                    && queue[k].1 < m.dims[1] && queue[k].2 < m.dims[2],
        {
            for dx in (-1isize)..=1isize
                invariant
                    m.wf(),
                    m.dims == old(m).dims,
                    m.voxels.len() == old(m).voxels.len(),
                    forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
                    visited.len() == m.voxels.len(),
                    queue.len() >= entry_len,
                    forall|k: int| 0 <= k < queue.len() ==> queue[k].0 < m.dims[0]
                        && queue[k].1 < m.dims[1] && queue[k].2 < m.dims[2],
            {
                if !(dx == 0 && dy == 0 && dz == 0) {
                    let nx = (cx as isize).wrapping_add(dx);
                    let ny = (cy as isize).wrapping_add(dy);
                    let nz = (cz as isize).wrapping_add(dz);
                    if nx >= 0 && nx < m.dims[0] as isize && ny >= 0 && ny < m.dims[1] as isize
                        && nz >= 0 && nz < m.dims[2] as isize
                    {
                        let nxs = nx as usize;
                        let nys = ny as usize;
                        let nzs = nz as usize;
                        assert(nxs < m.dims[0] && nys < m.dims[1] && nzs < m.dims[2]);
                        let nidx = m.index(nxs, nys, nzs);
                        if m.voxels[nidx].is_some() && !visited[nidx] {
                            visited[nidx] = true;
                            queue.push((nxs, nys, nzs));
                        }
                    }
                }
            }
        }
    }
}

/// swap_material_block's expansion (evolution.rs:556-578): identical to
/// `expand_shrink`'s eligibility (occupied and unvisited).
fn expand_swap(
    m: &mut VoxelMorphology,
    visited: &mut Vec<bool>,
    queue: &mut Vec<(usize, usize, usize)>,
    cx: usize,
    cy: usize,
    cz: usize,
)
    requires
        m.wf(),
        visited.len() == m.voxels.len(),
        forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
        forall|k: int| 0 <= k < queue.len() ==> queue[k].0 < m.dims[0] && queue[k].1 < m.dims[1]
            && queue[k].2 < m.dims[2],
    ensures
        final(m).wf(),
        final(m).dims == old(m).dims,
        final(m).voxels.len() == old(m).voxels.len(),
        forall|i: int| 0 <= i < final(m).voxels.len() ==> gene_canonical(final(m).voxels[i]),
        final(visited).len() == final(m).voxels.len(),
        final(queue).len() >= old(queue).len(),
        forall|k: int| 0 <= k < final(queue).len() ==> final(queue)[k].0 < final(m).dims[0]
            && final(queue)[k].1 < final(m).dims[1] && final(queue)[k].2 < final(m).dims[2],
{
    let entry_len = queue.len();
    for dz in (-1isize)..=1isize
        invariant
            m.wf(),
            m.dims == old(m).dims,
            m.voxels.len() == old(m).voxels.len(),
            forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
            visited.len() == m.voxels.len(),
            queue.len() >= entry_len,
            forall|k: int| 0 <= k < queue.len() ==> queue[k].0 < m.dims[0] && queue[k].1 < m.dims[1]
                && queue[k].2 < m.dims[2],
    {
        for dy in (-1isize)..=1isize
            invariant
                m.wf(),
                m.dims == old(m).dims,
                m.voxels.len() == old(m).voxels.len(),
                forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
                visited.len() == m.voxels.len(),
                queue.len() >= entry_len,
                forall|k: int| 0 <= k < queue.len() ==> queue[k].0 < m.dims[0]
                    && queue[k].1 < m.dims[1] && queue[k].2 < m.dims[2],
        {
            for dx in (-1isize)..=1isize
                invariant
                    m.wf(),
                    m.dims == old(m).dims,
                    m.voxels.len() == old(m).voxels.len(),
                    forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
                    visited.len() == m.voxels.len(),
                    queue.len() >= entry_len,
                    forall|k: int| 0 <= k < queue.len() ==> queue[k].0 < m.dims[0]
                        && queue[k].1 < m.dims[1] && queue[k].2 < m.dims[2],
            {
                if !(dx == 0 && dy == 0 && dz == 0) {
                    let nx = (cx as isize).wrapping_add(dx);
                    let ny = (cy as isize).wrapping_add(dy);
                    let nz = (cz as isize).wrapping_add(dz);
                    if nx >= 0 && nx < m.dims[0] as isize && ny >= 0 && ny < m.dims[1] as isize
                        && nz >= 0 && nz < m.dims[2] as isize
                    {
                        let nxs = nx as usize;
                        let nys = ny as usize;
                        let nzs = nz as usize;
                        assert(nxs < m.dims[0] && nys < m.dims[1] && nzs < m.dims[2]);
                        let nidx = m.index(nxs, nys, nzs);
                        if m.voxels[nidx].is_some() && !visited[nidx] {
                            visited[nidx] = true;
                            queue.push((nxs, nys, nzs));
                        }
                    }
                }
            }
        }
    }
}

// ==================== Mutation operators (evolution.rs:344-602) ====================
//
// Each operator's random choices are abstracted as parameters, so the properties
// hold for every possible RNG outcome. The candidate scans of the originals
// (evolution.rs:364-399, 445-484, 531-541) only read the morphology, so the chosen
// start cell is taken as a parameter satisfying the same bounds the scans guarantee.

/// grow_region (evolution.rs:363): flood-fill `material` into up to `size` cells
/// starting at `start`. The material is the one drawn at evolution.rs:405-409.
fn grow_region(
    m: &mut VoxelMorphology,
    start: (usize, usize, usize),
    size: usize,
    material: Material,
)
    requires
        m.wf(),
        m.coords_in_bounds(start.0, start.1, start.2),
        size >= 1, // drawn from 1..=5 at evolution.rs:404
        material.material_type == MaterialType::CardiacMuscle || material.material_type
            == MaterialType::Skin,
        forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
    ensures
        final(m).wf(),
        final(m).dims == old(m).dims,
        final(m).voxels.len() == old(m).voxels.len(), // (1) genome length preserved
        forall|i: int| 0 <= i < final(m).voxels.len() ==> gene_canonical(final(m).voxels[i]), // (2) gene bounds
{
    let n = m.voxels.len();
    let mut queue: Vec<(usize, usize, usize)> = Vec::new();
    queue.push(start);
    let mut visited: Vec<bool> = Vec::new();
    for vi in 0..n
        invariant
            vi <= n,
            visited.len() == vi,
    {
        visited.push(false);
    }
    let start_idx = m.index(start.0, start.1, start.2);
    visited[start_idx] = true;
    let mut head: usize = 0;
    // In this model `queue.len()` is exactly the original `grown.len()`: both count
    // the start cell plus every enqueued neighbor (each cell is enqueued at most once,
    // guarded by `visited`). The loop condition `queue.len() < size` is therefore the
    // original's `if grown.len() >= size { break; }` (evolution.rs:417); the original
    // pops one extra cell before breaking, which has no observable effect.
    while head < queue.len() && queue.len() < size
        invariant
            m.wf(),
            m.dims == old(m).dims,
            m.voxels.len() == old(m).voxels.len(),
            forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
            head <= queue.len(),
            head <= size,
            visited.len() == m.voxels.len(),
            forall|k: int| 0 <= k < queue.len() ==> queue[k].0 < m.dims[0] && queue[k].1 < m.dims[1]
                && queue[k].2 < m.dims[2],
        decreases (size as int) - (head as int),
    {
        let (cx, cy, cz) = queue[head];
        head += 1;
        let idx = m.index(cx, cy, cz);
        m.voxels[idx] = Some(material);
        expand_grow(m, &mut visited, &mut queue, cx, cy, cz);
    }
}

/// shrink_region (evolution.rs:443): clear up to `size` occupied cells starting at
/// `start` (a surface cell chosen by the candidate scan).
fn shrink_region(
    m: &mut VoxelMorphology,
    start: (usize, usize, usize),
    size: usize,
)
    requires
        m.wf(),
        m.coords_in_bounds(start.0, start.1, start.2),
        size >= 1, // drawn from 1..=5 at evolution.rs:489
        forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
    ensures
        final(m).wf(),
        final(m).dims == old(m).dims,
        final(m).voxels.len() == old(m).voxels.len(), // (1) genome length preserved
        forall|i: int| 0 <= i < final(m).voxels.len() ==> gene_canonical(final(m).voxels[i]), // (2) gene bounds
{
    let n = m.voxels.len();
    let mut queue: Vec<(usize, usize, usize)> = Vec::new();
    queue.push(start);
    let mut visited: Vec<bool> = Vec::new();
    for vi in 0..n
        invariant
            vi <= n,
            visited.len() == vi,
    {
        visited.push(false);
    }
    let start_idx = m.index(start.0, start.1, start.2);
    visited[start_idx] = true;
    let mut head: usize = 0;
    while head < queue.len() && queue.len() < size
        invariant
            m.wf(),
            m.dims == old(m).dims,
            m.voxels.len() == old(m).voxels.len(),
            forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
            head <= queue.len(),
            head <= size,
            visited.len() == m.voxels.len(),
            forall|k: int| 0 <= k < queue.len() ==> queue[k].0 < m.dims[0] && queue[k].1 < m.dims[1]
                && queue[k].2 < m.dims[2],
        decreases (size as int) - (head as int),
    {
        let (cx, cy, cz) = queue[head];
        head += 1;
        let idx = m.index(cx, cy, cz);
        m.voxels[idx] = None;
        expand_shrink(m, &mut visited, &mut queue, cx, cy, cz);
    }
}

/// swap_material_block (evolution.rs:526): recolor up to `size` occupied cells with
/// `new_mat` (drawn from [passive, cardiac_muscle, skin] at evolution.rs:527-528).
fn swap_material_block(
    m: &mut VoxelMorphology,
    start: (usize, usize, usize),
    size: usize,
    new_mat: Material,
)
    requires
        m.wf(),
        m.coords_in_bounds(start.0, start.1, start.2),
        size >= 3, // drawn from 3..=15 at evolution.rs:546
        new_mat.material_type == MaterialType::Passive || new_mat.material_type
            == MaterialType::CardiacMuscle || new_mat.material_type == MaterialType::Skin,
        forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
    ensures
        final(m).wf(),
        final(m).dims == old(m).dims,
        final(m).voxels.len() == old(m).voxels.len(), // (1) genome length preserved
        forall|i: int| 0 <= i < final(m).voxels.len() ==> gene_canonical(final(m).voxels[i]), // (2) gene bounds
{
    let n = m.voxels.len();
    let mut queue: Vec<(usize, usize, usize)> = Vec::new();
    queue.push(start);
    let mut visited: Vec<bool> = Vec::new();
    for vi in 0..n
        invariant
            vi <= n,
            visited.len() == vi,
    {
        visited.push(false);
    }
    let start_idx = m.index(start.0, start.1, start.2);
    visited[start_idx] = true;
    let mut head: usize = 0;
    while head < queue.len() && queue.len() < size
        invariant
            m.wf(),
            m.dims == old(m).dims,
            m.voxels.len() == old(m).voxels.len(),
            forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
            head <= queue.len(),
            head <= size,
            visited.len() == m.voxels.len(),
            forall|k: int| 0 <= k < queue.len() ==> queue[k].0 < m.dims[0] && queue[k].1 < m.dims[1]
                && queue[k].2 < m.dims[2],
        decreases (size as int) - (head as int),
    {
        let (cx, cy, cz) = queue[head];
        head += 1;
        let idx = m.index(cx, cy, cz);
        m.voxels[idx] = Some(new_mat);
        expand_swap(m, &mut visited, &mut queue, cx, cy, cz);
    }
}

/// enforce_symmetry (evolution.rs:582): mirror the x-axis halves. Only copies
/// existing voxels to other in-bounds positions.
fn enforce_symmetry(m: &mut VoxelMorphology)
    requires
        m.wf(),
        forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
    ensures
        final(m).wf(),
        final(m).dims == old(m).dims,
        final(m).voxels.len() == old(m).voxels.len(), // (1) genome length preserved
        forall|i: int| 0 <= i < final(m).voxels.len() ==> gene_canonical(final(m).voxels[i]), // (2) gene bounds
{
    let d0 = m.dims[0];
    let d1 = m.dims[1];
    let d2 = m.dims[2];
    let mid = d0 / 2;
    for z in 0..d2
        invariant
            m.wf(),
            m.dims == old(m).dims,
            m.voxels.len() == old(m).voxels.len(),
            m.dims[0] == d0,
            m.dims[1] == d1,
            m.dims[2] == d2,
            2 * mid <= d0,
            forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
    {
        for y in 0..d1
            invariant
                m.wf(),
                m.dims == old(m).dims,
                m.voxels.len() == old(m).voxels.len(),
                m.dims[0] == d0,
                m.dims[1] == d1,
                m.dims[2] == d2,
                2 * mid <= d0,
                z < d2,
                forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
        {
            for x in 0..mid
                invariant
                    m.wf(),
                    m.dims == old(m).dims,
                    m.voxels.len() == old(m).voxels.len(),
                    m.dims[0] == d0,
                    m.dims[1] == d1,
                    m.dims[2] == d2,
                    2 * mid <= d0,
                    y < d1,
                    z < d2,
                    forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
            {
                // In-loop facts: 0 <= x < mid and 2*mid <= dims[0], so
                // 0 <= dims[0] - 1 - x < dims[0] (all linear arithmetic).
                proof {
                    assert(0 <= (d0 as int) - 1 - (x as int) && (d0 as int) - 1 - (x as int)
                        < (d0 as int));
                }
                let mirror_x = d0 - 1 - x;
                let idx = m.index(x, y, z);
                let mirror_idx = m.index(mirror_x, y, z);
                m.voxels[mirror_idx] = m.voxels[idx];
            }
        }
    }
}

/// single_voxel_mutate (evolution.rs:596): toggle one voxel between empty and
/// `Material::passive()`.
fn single_voxel_mutate(m: &mut VoxelMorphology, idx: usize)
    requires
        m.wf(),
        idx < m.voxels.len(), // the draw at evolution.rs:597 is 0..voxels.len()
        forall|i: int| 0 <= i < m.voxels.len() ==> gene_canonical(m.voxels[i]),
    ensures
        final(m).wf(),
        final(m).dims == old(m).dims,
        final(m).voxels.len() == old(m).voxels.len(), // (1) genome length preserved
        forall|i: int| 0 <= i < final(m).voxels.len() ==> gene_canonical(final(m).voxels[i]), // (2) gene bounds
{
    m.voxels[idx] = match m.voxels[idx] {
        None => Some(Material::passive()),
        Some(_) => None,
    };
}

// ==================== Crossover (evolution.rs:238) ====================

/// crossover returns a child whose genome has exactly the parents' length, for all
/// RNG outcomes. The random choices are abstracted as parameters:
/// - `comp2`: a connected component of parent2 as produced by
///   `find_connected_components` (evolution.rs:287); every emitted tuple satisfies
///   the same coordinate bounds the scan loops guarantee.
/// - `use_graft`: the outcome of `!comps1.is_empty() && !comps2.is_empty() &&
///   rng.gen::<f64>() < 0.5` (evolution.rs:248).
/// - `graft_offset`: the offset draws at evolution.rs:252-254 (the original draws
///   from `0..dims[i].saturating_sub(1)`; this mirror proves the property for
///   arbitrary offsets — the clamps at evolution.rs:257-259 bound the result
///   regardless, modeled with wrapping addition per release-mode semantics).
/// - `take`: the per-voxel outcomes of `rng.gen::<f64>() > p` (evolution.rs:275),
///   abstracted as one boolean per voxel. The probability `p` depends only on the
///   blend center and position, so any per-voxel boolean function is subsumed.
///
/// Note: dims >= 1 is required. In the equal-dims case the original would panic on
/// an empty `gen_range` (evolution.rs:252-265) for a zero dimension; a zero-dim
/// parent1 genome is degenerate (its voxel vector is empty) in any case.
fn crossover(
    parent1: &XenobotBody,
    parent2: &XenobotBody,
    comp2: &Vec<(usize, usize, usize, Material)>,
    use_graft: bool,
    graft_offset: (usize, usize, usize),
    take: &Vec<bool>,
) -> (child: XenobotBody)
    requires
        parent1.morphology.wf(),
        parent2.morphology.wf(),
        forall|i: int| 0 <= i < parent1.morphology.voxels.len() ==> gene_canonical(
            parent1.morphology.voxels[i],
        ),
        forall|i: int| 0 <= i < parent2.morphology.voxels.len() ==> gene_canonical(
            parent2.morphology.voxels[i],
        ),
        take.len() == parent1.morphology.voxels.len(),
        forall|k: int| 0 <= k < comp2.len() ==> comp2[k].0 < parent2.morphology.dims[0]
            && comp2[k].1 < parent2.morphology.dims[1] && comp2[k].2 < parent2.morphology.dims[2],
        forall|k: int| 0 <= k < comp2.len() ==> gene_canonical(Some(comp2[k].3)),
        // The original panics (empty gen_range) when the equal dimensions are 0; a
        // zero-dimension parent1 genome is degenerate (voxels is empty) regardless.
        parent1.morphology.dims[0] >= 1,
        parent1.morphology.dims[1] >= 1,
        parent1.morphology.dims[2] >= 1,
    ensures
        child.morphology.wf(),
        child.morphology.dims == parent1.morphology.dims,
        child.morphology.voxels.len() == parent1.morphology.voxels.len(), // (1) genome length preserved
        forall|i: int| 0 <= i < child.morphology.voxels.len() ==> gene_canonical(
            child.morphology.voxels[i],
        ),
{
    let mut child = XenobotBody {
        morphology: VoxelMorphology {
            dims: parent1.morphology.dims,
            voxels: parent1.morphology.voxels.clone(),
        },
    };
    if parent1.morphology.dims != parent2.morphology.dims {
        // evolution.rs:240-242: child is parent1's clone, so all properties hold.
        return child;
    }
    let d0 = parent1.morphology.dims[0];
    let d1 = parent1.morphology.dims[1];
    let d2 = parent1.morphology.dims[2];
    assert(child.morphology.voxels.len() == parent2.morphology.voxels.len());
    if use_graft && comp2.len() > 0 {
        // evolution.rs:248-261: graft a connected component of parent2 into the
        // child, with each coordinate clamped into the child's bounds.
        let comp2_len = comp2.len();
        let ox = graft_offset.0;
        let oy = graft_offset.1;
        let oz = graft_offset.2;
        for k in 0..comp2_len
            invariant
                child.morphology.wf(),
                child.morphology.dims[0] == d0,
                child.morphology.dims[1] == d1,
                child.morphology.dims[2] == d2,
                child.morphology.voxels.len() == parent1.morphology.voxels.len(),
                d0 >= 1,
                d1 >= 1,
                d2 >= 1,
                d0 <= isize::MAX as usize,
                d1 <= isize::MAX as usize,
                d2 <= isize::MAX as usize,
                comp2.len() == comp2_len,
                forall|k2: int| 0 <= k2 < comp2.len() ==> gene_canonical(Some(comp2[k2].3)),
                forall|i: int| 0 <= i < child.morphology.voxels.len() ==> gene_canonical(
                    child.morphology.voxels[i],
                ),
        {
            let (x, y, z, mat) = comp2[k];
            let nx = (x as isize).wrapping_add(ox as isize).clamp(0, d0 as isize - 1) as usize;
            let ny = (y as isize).wrapping_add(oy as isize).clamp(0, d1 as isize - 1) as usize;
            let nz = (z as isize).wrapping_add(oz as isize).clamp(0, d2 as isize - 1) as usize;
            assert(nx < d0 && ny < d1 && nz < d2);
            child.morphology.set(nx, ny, nz, mat);
        }
    } else {
        // evolution.rs:262-282: per-voxel blend; each voxel is either kept from
        // parent1 or replaced with parent2's voxel at the same index.
        let p2_len = parent2.morphology.voxels.len();
        let take_len = take.len();
        for z in 0..d2
            invariant
                child.morphology.wf(),
                child.morphology.dims[0] == d0,
                child.morphology.dims[1] == d1,
                child.morphology.dims[2] == d2,
                child.morphology.voxels.len() == p2_len,
                take.len() == take_len,
                take_len == child.morphology.voxels.len(),
                parent2.morphology.voxels.len() == p2_len,
                forall|i: int| 0 <= i < parent2.morphology.voxels.len() ==> gene_canonical(
                    parent2.morphology.voxels[i],
                ),
                forall|i: int| 0 <= i < child.morphology.voxels.len() ==> gene_canonical(
                    child.morphology.voxels[i],
                ),
        {
            for y in 0..d1
                invariant
                    child.morphology.wf(),
                    child.morphology.dims[0] == d0,
                    child.morphology.dims[1] == d1,
                    child.morphology.dims[2] == d2,
                    child.morphology.voxels.len() == p2_len,
                    take.len() == take_len,
                    take_len == child.morphology.voxels.len(),
                    parent2.morphology.voxels.len() == p2_len,
                    z < d2,
                    forall|i: int| 0 <= i < parent2.morphology.voxels.len() ==> gene_canonical(
                        parent2.morphology.voxels[i],
                    ),
                    forall|i: int| 0 <= i < child.morphology.voxels.len() ==> gene_canonical(
                        child.morphology.voxels[i],
                    ),
            {
                for x in 0..d0
                    invariant
                        child.morphology.wf(),
                        child.morphology.dims[0] == d0,
                        child.morphology.dims[1] == d1,
                        child.morphology.dims[2] == d2,
                        child.morphology.voxels.len() == p2_len,
                        take.len() == take_len,
                        take_len == child.morphology.voxels.len(),
                        parent2.morphology.voxels.len() == p2_len,
                        y < d1,
                        z < d2,
                        forall|i: int| 0 <= i < parent2.morphology.voxels.len() ==> gene_canonical(
                            parent2.morphology.voxels[i],
                        ),
                        forall|i: int| 0 <= i < child.morphology.voxels.len() ==> gene_canonical(
                            child.morphology.voxels[i],
                        ),
                {
                    let idx = child.morphology.index(x, y, z);
                    if take[idx] {
                        child.morphology.voxels[idx] = parent2.morphology.voxels[idx];
                    }
                }
            }
        }
    }
    child
}

// ==================== Tournament selection (evolution.rs:221) ====================

/// select_parent returns the index of a population member: the first draw
/// `first` and every candidate draw `rest[i]` index into `scores`
/// (evolution.rs:222-224 draws `rng.gen_range(0..population.len())`), and the
/// returned index is always one of those draws. The scores abstract
/// `mo.scalar(&weights) + novelty_weight * mo.novelty` with `unwrap_or(0.0)`
/// (evolution.rs:225-230) as an i64; the in-bounds property is independent of the
/// score arithmetic. The original returns `&population[best]`; the index returned
/// here is exactly that reference's index.
fn select_parent(
    scores: &[i64],
    tournament_size: usize,
    first: usize,
    rest: &Vec<usize>,
) -> (best: usize)
    requires
        scores.len() >= 1,
        first < scores.len(),
        rest.len() + 1 >= tournament_size, // one initial draw + one per loop iteration
        forall|k: int| 0 <= k < rest.len() ==> rest[k] < scores.len(),
    ensures
        best < scores.len(), // (3) always a member of the population
{
    let mut best = first;
    for i in 1..tournament_size
        invariant
            best < scores.len(),
            scores.len() >= 1,
            rest.len() + 1 >= tournament_size,
            forall|k: int| 0 <= k < rest.len() ==> rest[k] < scores.len(),
    {
        let cand = rest[i - 1];
        if scores[cand] > scores[best] {
            best = cand;
        }
    }
    best
}

} // verus!

fn main() {}
