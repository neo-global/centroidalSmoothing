# meshOptimization motion solver: vendored sources

Second smoother of centroidalSmoothing, selected in `snapControls` with `solver meshOptimization;`
(library `libmeshOptimizationSolver.so` in the `libs` of `controlDict`). Options: see the header of
`meshOptimizationMotionSolver.H`.

## Sources

| Here | From | State |
|---|---|---|
| `external/Mesh_smoothing_3/` | https://github.com/fprotais/Mesh_optimization `010e04f` (2026-10-26, merge of PR #9), directory `Mesh_smoothing_3/` | upstream + `external/Mesh_optimization_virtual_vertices.patch` + the local deviations below; `internal/LBFGS-Lite/src` and its `CMakeLists.txt` left out (example only) |
| `external/Mesh_optimization_virtual_vertices.patch` | otaolafranc/salome-octree-mesher `related/smoothers_poly/patches/` (`ce51650`) | verbatim |
| `external/poly_decomposition.h` | otaolafranc/salome-octree-mesher `drivers/poly_decomposition.h` (`ce51650`) | verbatim (its `Options::from_env()` is not used: the options come from `meshOptimizationCoeffs`) |
| `meshOptimizationMotionSolver.{H,C}` | new | adapter, modelled on salome-octree-mesher `drivers/mesh_optimization/mo_optimize.cpp` |

Mesh_optimization is GPL-3.0 (`external/Mesh_smoothing_3/LICENSE`), like OpenFOAM. Header only; needs
Eigen 3.3+ (`/usr/include/eigen3`, see `Make/options`), C++20 (the library alone is compiled with
`-std=c++20`: upstream relies on C++20's optional `typename`) and OpenMP.

**To sync**: replace `external/Mesh_smoothing_3/` by upstream's `Mesh_smoothing_3/`, then
`git apply external/Mesh_optimization_virtual_vertices.patch` (it applies on `010e04f`); if it no
longer applies, re-do it by hand: it is small (virtual vertices are locked, recomputed from the real
vertices before every energy evaluation, their gradient distributed to the real vertices). Then
re-apply the local deviations below (`rg -n "LOCAL DEVIATION" external/` lists them).

## Local deviations (performance and logging; marked `LOCAL DEVIATION` in the code)

Speed on the reactor case (453k cells, 11.7M sub-tetrahedra, 16 threads): pass before snapping
0.875 -> 0.38 s per L-BFGS iteration, same results (bit-identical on the cylinder with the reduced
L-BFGS).

| File | Change |
|---|---|
| `internal/Tetrahedral_mesh_smoother.h` | `gather_energy_gradient`: one pass accumulating a `Vector3d` per vertex, fully locked real vertices skipped, `schedule(dynamic,1024)`. `distribute_virtual_gradient`: CSR map real -> virtual vertices (`_real2virtual_offset`, `_real2virtual`, built in `set_virtual_vertices`), parallel over real vertices in the original order (bit-identical). `free_coords()`: list of unlocked coordinates, given to the minimizer in `run_untangling` (unless `laplacian_precond`) and `run_quality_maximization`. The four messages of `run_quality_maximization` only if `verbose` (were printed by every MPI rank) |
| `internal/Function_minimizer.h` | `free_coords`: L-BFGS runs on the free coordinates only (locked ones stay put anyway); falls back to the full vector with `_max_step` or `_precond` |
| `internal/LBFGS-Lite/include/lbfgs.hpp` | `lbfgs::par`: OpenMP `dot`, `axpby`, `sum`, `scaled_copy`, `max_abs` (above 65536 entries) for the vector operations of the line search, the two-loop recursion and the convergence tests |
| `Mesh_smoothing_3.h`, `internal/Mesh_smoothing_3_impl.hpp` | `set_max_number_of_lbfgs_iteration()` (default 500 as upstream's hard-coded value): `maxLbfgsIter` |
| `Mesh_smoothing_3.h`, `internal/Mesh_smoothing_3_impl.hpp`, `internal/Tetrahedral_mesh_smoother.h` | `set_min_number_of_iteration()` (`min_iter`: no convergence stop before it, untangling and quality maximization), `set_lbfgs_tolerances()` (`lbfgs_delta`, `lbfgs_g_epsilon`; <= 0: LBFGS-Lite defaults 1e-6, 1e-5): `minIter`, `lbfgsDelta`, `lbfgsGEpsilon`. Reactor, 6 procs: minIter 20, 1e-9, 1e-7 ran 4536 L-BFGS iterations instead of 1008 (1789 s vs 502 s) for the same mesh (avg non-orthogonality 5.29 vs 5.27): the default stop is converged |

## The patch: polyhedral cells

Mesh_optimization only knows tetrahedra, pyramids, prisms and hexahedra. The patch adds virtual
(dependent) vertices to it: `Mesh_smoother::set_virtual_vertex(v, {(node, weight)...})`.
`poly_decomposition.h` splits a polyhedron into one tetrahedron per face edge
(face centre, edge, cell centre) = OpenFOAM's face pyramids split along the face fan; face and cell
centres are virtual vertices whose weights reproduce the OpenFOAM centres on the input. The target of
each sub-tetrahedron puts the cell centre on the face normal (non-orthogonality 0).

## Adapter: what it does with a snappyHexMesh mesh

- Cells: `cellDecomposition polyhedral` (default): every cell as a polyhedron. `mixed`: hexahedra,
  prisms, pyramids and tetrahedra (OpenFOAM cell models; same point order as VTK, orientation by
  majority vote per type, as `mo_optimize`) with Mesh_optimization's regular elements as target,
  other cells polyhedral. Cells whose points are all frozen are left out.
- Points: non-processor coupled (cyclic) and non-`smoothingPatches` points frozen; boundary points frozen with
  `boundarySmoothing false` (snappy's pass before snapping). Otherwise surface points get the
  boundary term (plane of the nearest target surface triangle at each boundary face; with
  `patchMatching` only among the surface regions of the face's patch), feature edge
  points (snappy `snappyFeatureConstraint` 2, or within `featureTolerance` x local min edge of the
  edge mesh) the curve term (tangent of the nearest edge mesh edge at each mesh edge along the
  feature; with `curveMatching` only on the edge's own feature line), corners (snappy 3 / edge mesh points without exactly 2 edges) frozen. Then
  `projectBoundary`: exact projection on the surface / edge mesh.
- Boundary points not snapped by snappy (`snappyFeatureConstraint` -1, e.g. the background mesh's
  outer boundary) slide only if within `featureTolerance` x local min edge of the target surface,
  otherwise frozen. Projection only if within half the local min edge (no jump to another part of
  the surface).
- Frozen points are copied back exactly (Mesh_optimization rescales coordinates internally).
- `boundaryWeight` 0.01 by default (Mesh_optimization: 1): with 1 the post-snap pass on a curved
  snapped surface hits the L-BFGS cap at every outer iteration and does not converge (reactor: 392 s
  per outer iteration); 0.01 converges (fidelity to the surface still better than newSmoothSolver).
- Quality guard (`qualityGuard true`): the energy keeps the face-centre sub-tetrahedra valid, not
  OpenFOAM's face-decomposition tets (from a face point), and has no skewness or twist term. The
  result is checked with `motionSmoother::checkMesh` and the `meshQualityControls` (snappy's
  defaults, `system/snappyHexMeshDict`, then the coefficients' `meshQualityControls`), plus
  boundary faces against `maxInternalSkewness` as checkMesh does (`boundarySkewnessAsInternal`);
  the displacement of all cells around the points of each face in error that was not before is
  halved (zero below 0.1), until none is left or the count stops going down (5 rounds; the rest is
  left to snappy's scaleMesh). The mesh is moved for the checks (polyMeshGeometry's shared base
  point test reads the mesh's own geometry) and left at the result, as newSmoothSolver does.
- `maxIter 0`: no smoothing (Mesh_optimization runs at least one outer iteration).
- Patch matching (`patchMatching true`, as upstream's `geogram_smooth_patch_matched`): a patch's
  targets are the surface regions (`g` groups of `targetSurfacesFile`) named as the patch or
  `<surface>_<region>`, or those listed in `patchRegions { <patch> (<regions>); }`; a patch without
  any: the whole surface. A boundary point's target (final projection, on-surface test of points
  snappy did not snap) is that of its patches, the whole surface if they differ.
- Curve ids (`curveMatching true`): the edge mesh is split into feature lines at points without
  exactly 2 edges or turning more than `curveSplitAngle` (45 deg); a mesh feature edge gets the line
  of the edge mesh edge nearest to its centre on the snapped mesh, a feature point its edges' line
  (the whole edge mesh if they differ). Curve id passed to Mesh_smoothing_3: line + 1, 0 = whole.
- Parallel, `parallelMode seams` (default): pass 1, every processor smooths its own part with its
  processor boundary points frozen (`nThreads` default: the cores shared by the ranks); pass 2, the
  points within `seamLayers` (3) cell layers of the processor boundaries are smoothed again from
  the pass 1 result, everything else frozen, gathered on the master. `parallelMode gather`: the
  whole problem on the master, as serial. Gathering: the problem of all processors
  (globalMeshData::mergePoints numbering, virtual centres and sub-tetrahedra with their
  references, boundary faces, feature edges with their line) is sent to the master, solved there,
  and the new coordinates sent back point to point; the other ranks wait sleeping (non-blocking
  probe every 20 ms: a blocking MPI receive polls and takes a core from the master's threads;
  with spinning ranks the master had 11 threads, 502 s instead of 400 s). Gathered passes use all
  cores by default. Reactor, 6 procs: seams 298 s, avg non-orthogonality 4.86; gather 400 s, 5.28;
  serial 420 s, 5.28. Memory: the
  whole problem on the master (as serial). Before (until 5aa50e6): every processor smoothed its
  own part with the processor points frozen (reactor, 6 procs: 87k points never smoothed, avg
  non-orthogonality 5.87 vs 5.28 serial; now 5.27).

## Quality guard: checkMesh face tets (`guardFaceTets`, default true)

snappy's quality checks use tets from a face base point; checkMesh uses (edge, face centre, cell centre). The guard
also runs `polyMeshTetDecomposition::checkFaceTets` and checks the neighbour tets of processor faces, which that
function leaves out (in parallel a processor face passes and fails once reconstructed).

## Experimental: hexCornerTets, concaveReference (both off by default)

- `hexCornerTets none|boundary|all`: hex cells also get their 8 corner tets (right-angle reference, input edge
  lengths). Reactor: fin-edge concave cells unchanged, concave 3275 -> 3438, nonOrth avg 4.87 -> 6.51, 7x slower.
- `concaveReference input|regular` (`concaveTolerance` 1e-3): cells concave at the start get the regular reference.
  Reactor: concave 3275 -> 3174 (interior 413 -> 324), max skewness 3.74 -> 3.93; fin-edge cells unchanged (also
  without the guard): their shape comes from snap's assignment of points to the convex fin edges.
