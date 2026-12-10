# Sync with upstream smoothMesh

Upstream: https://github.com/tkeskita/smoothMesh (GPL-3.0)

| | commit |
|---|---|
| Previous base (core copied 2026-10) | `39812f2` (2025-11-08, merge of PR #35) |
| **Ported now** | `7d0fba7d053a38ab4eac48b53d8895a000d7f75` (2026-12-06) |

Built and tested against OpenFOAM.com **v2606**. Upstream builds unmodified on v2606
(no API patch needed; `smoothMesh-2606/` scratch copy was not required).

## Layout: core vs adapter

| Upstream file | Here | State |
|---|---|---|
| `src/smoothMesh.C` | `newSmoothSolver/smoothMesh/smoothMesh.C` | verbatim + parallel sync fixes (see deviations) |
| `src/boundaryPointSmoothing.C` | `newSmoothSolver/smoothMesh/boundaryPointSmoothing.C` | verbatim + 0/0 guard + parallel sync fixes (see deviations) |
| `src/orthogonalBoundaryBlending.C` | `newSmoothSolver/smoothMesh/orthogonalBoundaryBlending.C` | verbatim + parallel sync fixes (see deviations) |
| `src/smoothMeshCommon.H` | `newSmoothSolver/smoothMesh/smoothMeshCommon.H` | **verbatim** |
| `main()` in `src/smoothMesh.C` | `newSmoothSolverMotionSolver::solve()` + `readCoeffs()` | adapter mirror |

`newSmoothSolverMotionSolver.C` includes the core with
`#define main smoothMeshStandaloneMain` / `#include "smoothMesh.C"` / `#undef main`:
all upstream free functions are compiled into the motion-solver library as-is, and
upstream `main()` becomes an unused function. **To sync**: copy the four files above
from upstream `src/`, re-apply the core deviations below (each is marked `LOCAL DEVIATION` in the
source) unless upstream fixed them, then port the diff of upstream `main()` into `solve()`/`readCoeffs()`
(`git diff <old>..<new> -- src/smoothMesh.C`, the hunks after `int main(`).

## Local deviations from upstream

| Where | Deviation | Reason |
|---|---|---|
| `boundaryPointSmoothing.C` `projectBoundaryPointsToEdgesAndSurfaces` | a feature edge point with no projections (all its surface neighbours are feature edge or corner points) is kept in place and frozen; the number is reported | upstream divides 0/0 there (SIGFPE). Hit on the snapped reactor mesh (smoothStage afterSnap, and standalone smoothMesh 7d0fba7 on the stock-snapped mesh). Reported upstream: tkeskita/smoothMesh#44; re-apply after a sync until fixed there |
| `snappyRefineDriver.C` `pinchRefine`, `meshRefinementBaffles.C` `findPinchPoints`/`fillPinches`, `refinementParameters` | `castellatedMeshControls`: `nPinchRefine` (0) refinement passes around pinches (kept cells touching only at a point or edge) before the split, capped by `maxCleanupLevel` (-1: highest surface level + 1); `fillPinches` (true) keeps a removed cell bridging a pinch when no surface lies between the touching cells | experimental. On the reactor every pinch is across a thin plate at an angle to the grid (fins, impeller), so fill does nothing and refinement does not converge (pinches 316 -> 152 -> 186, small-det cells 24 -> 48); results in results/cmp/comparison.md |
| `snappyRefineDriver.C` `determinantRefine` (in `splitAndMergeBaffles`, before `dupNonManifoldPoints`) | `castellatedMeshControls`: `nDetRefine` (0) passes refining, after the split, the kept cells with determinant < `minDetRefine` (1e-3), capped by `maxCleanupLevel` | a hex in a corner with internal faces in only 2 directions has determinant 0 wherever its points go; its 8 children each have a sibling face in every direction and nothing is removed after the split. Reactor: 24 cells refined in one pass, final mesh 8 -> 0 small-det cells |
| `snappySnapDriverFeature.C` `reverseAttractMeshPoints`, `snappySnapDriver.C` `doSnap`, `snapParameters` | `snapControls` `castellatedAttraction` (true; warns if maxBoundarySkewness > 4): a feature edge/point attracts the mesh point nearest to it in the castellated mesh (positions stored at the start of snapping), the attraction from its current position; `castellatedAttractionPoints` (true): also for feature points. A castellated choice beyond its snap distance falls back to the current nearest | at a convex edge the castellated nearest is a convex step of the staircase (3 cells around the edge per layer); after patch smoothing and projection a flat point (2 cells) can be the nearest, and one of its cells wraps the edge. Reactor (fins at 45 deg): fin-edge concave cells 2723 -> 12, cells with skewness > 3 2726 -> 40, with maxInternal/BoundarySkewness 3.5; boundary faces need maxBoundarySkewness <= 4 (else skewed faces at the fins' inner edges are accepted) |
| `snappySnapDriver.C` `smoothDisplacement`, `snapParameters` | `snapControls` `planarSplitFaces` (false): after each displacement-smoothing iteration, the hanging points of split faces (non-patch points with a level above a cell's) take the average displacement of their coarse edge's two corners (mid-edge) or of the 4 mid-edge points (mid-face), synced across processors | the Laplacian moves hanging points with the fine side, so coarse split faces fold (concave cells at refinement interfaces). Reactor: snap-only concave 22642 -> 8291 (more coplanar faces, so checkMesh's count rises); after meshOptimization 431 -> 397, max skew unchanged, about 60 plain cells next to the split faces now concave |
| `meshRefinementMerge.C` `mergePatchFacesUndo`, `mergeEdgesUndo` | the undo loops also check face-face connectivity (`primitiveMesh::checkFaceFaces`: duplicate faces, non-consecutive shared points) and undo the merges that cause it (decided from the faces it reports: it returns false even with errors); they also check checkMesh's face tets (`polyMeshTetDecomposition::checkFaceTets`; `checkFaceTets false` restores upstream): snappy's tests use base-point tets and let a merged face at a refined fin corner through; `meshQualityControls` `checkFaceFaces false` restores upstream | upstream has the check commented out; on the reactor two symmetric impeller cells kept a pentagon with three collinear points sharing them with a triangle (checkMesh: 2 duplicate faces, 2 non-consecutive, 6 edgeFaces) after merging, with some smoothed positions (meshOptimization parallelMode seams, polyReference regular) |
| `smoothMesh.C` `edgeCenterEdgeAngleDeg` | a zero-length vector (a proposed move collapses an edge) gives angle 0, so the points are frozen as too small edge angle | upstream divides 0/0 (SIGFPE). Hit on the snapped reactor mesh with `maxStepLength` large (upstream default VGREAT) in the smoothing after snapping. Not reported upstream yet |
| `smoothMesh.C` `findInternalMeshPoints` | `isInternalPoint` synced (`andEqOp`); internal points counted once | a processor-boundary point whose boundary faces are all on the neighbouring processor was internal on one side and boundary on the other: the copies were smoothed differently, and `propagateInnerNeighInfo` aborted ("N is not boundary point") on snappy's own decomposition (parallel snappyHexMeshMod failed for every smoothStage; same abort with standalone smoothMesh 7d0fba7 on that decomposition) (tkeskita/smoothMesh#45) |
| `boundaryPointSmoothing.C` `classifyBoundaryPoints` | a point is classified by the lowest-index non-processor patch it touches on any processor (`minEqOp`), not by the first local patch including processor patches; `isConnectedToInternalPoint`, `isCornerPoint`, `isFeatureEdgePoint` synced (`orEqOp`); counts per shared point once | serial order is by patch index, so serial results are unchanged; before, the classification depended on the decomposition and `smoothingPatches ".*"` also matched `procBoundary*`; standalone counted 92 feature edge points in parallel vs 80 in serial |
| `orthogonalBoundaryBlending.C` `calculatePointHopsToBoundary` | zero hops synced before the propagation | same processor-boundary case |
| `smoothMesh.C` `findClosestPoints` | missing 1st/2nd closest boundary neighbour tolerated locally, checked after the processor sync | with the synced classification a boundary point may have its closest boundary neighbours only on the neighbouring processor (upstream already allows this for the 3rd) |
| `orthogonalBoundaryBlending.C` `calculateBoundaryPointNormals` | previous normal kept on one copy of each shared point (others zeroed) before the face normals are added and summed over processors | `pointNormals` is not reset, so the previous normal is added once in serial but once per processor in parallel: shared-point normals and the surface projection differed from serial from the 2nd iteration on (likely the cause of upstream issue #2, serial/parallel difference) |
| `smoothMesh.C` `generatePointNeighPoints`, `getNeighbourPoints`, `calcMinMaxFaceAngleForEdge`; `calcCurrentMinMaxFaceAnglesForEdges` (face point-averages once per iteration); `orthogonalBoundaryBlending.C` `getPatchPointIndices` | performance only: stored `cellPoints`/`edgeFaces`/`edgeCells` addressing by reference instead of per-call on-the-fly lists and copies; hash set / bitSet instead of `findIndex` + one-by-one `List::append` (quadratic) | reactor `both` 100 it.: snappy 757 s -> 459 s serial (with the adapter change below), 294 s -> 213 s on 6 processors; output bit-identical (cylinder, reactor serial and parallel). Costs memory for the stored addressing |
| `smoothMesh.C` `calcCurrentMinMaxFaceAnglesForEdges`, `calcMinMaxFaceAngleForEdge`; new `smoothMeshThreads.H` | per-edge face-angle pass on threads (`newSmoothSolverCoeffs/nThreads`, default 1; each edge writes only its own slot); per-thread reused buffers instead of five lists per call | reactor `both` 100 it.: serial 442 s (1 thread), 376 s (16 threads); 6 processes x 2 threads 188 s. Bit-identical for any thread count (cylinder, reactor serial and parallel). With MPI the load is processes x nThreads |
| `smoothMesh.C` `restrictEdgeAngleDeterioration`, `restrictEdgeAngle` (angle split into `edgeCenterEdgeAngleDeg`) | with `nThreads` > 1 the angle test of every (point, face) pair runs on threads (reads only newPoints and the current mesh); flags are then set on one thread in the original order (only ever set to true). Both paths share `edgeCenterEdgeAngleDeg` | reactor 327 -> 279 s serial (16 threads), 173 -> 172 s (6 processes x 2 threads); output and per-iteration frozen counts identical |
| `smoothMesh.C` `restrictFaceAngleDeterioration` (point walk) | with `nThreads` > 1 the angle evaluations the sequential walk is expected to need are precomputed on threads; the walk (order, tests, freezing) is unchanged and uses a precomputed value only when its arguments are exactly those it was computed with (centre position tracked by a flag, never by coordinate comparison), otherwise evaluates as before. `-DSMOOTHMESH_VERIFY_FACEANGLE_CACHE` recomputes every used value and aborts on a bitwise difference | same frozen points by construction. Verified on the reactor (`both`, 100 it.): 31.6 M values serial, 31.3 M on 6 processes, 0 mismatches, ~94% from the precomputation; output bit-identical. Reactor: 376 -> 327 s serial (16 threads), 188 -> 173 s (6 processes x 2 threads) |
| `smoothMesh.C` `restrictFaceAngleDeterioration`, `findCellFacePair` | mesh sizes no longer `static const` | taken from the first mesh in the process: inside snappy the smoother runs on more than one mesh (`both`), a different edge count would give wrong-size lists (not triggered in the test cases) |
| `solve()` vs `main()` | options read from `newSmoothSolverCoeffs` instead of argList | motion solver API |
| `solve()` vs `main()` | the mesh is moved once per iteration (removed the extra `movePoints` at the start of each iteration) | same as upstream; the extra call recomputed the geometry for unchanged points |
| `solve()` vs `main()` | no mesh/field writing, no `runTime++`; final points returned as `pointDisplacement` | snappy owns time and writing; the result must go through `curPoints()` so snappy's quality checks see it |
| `solve()` vs `main()` | debug point fields (`isFeatureEdgePoint`, `isFrozenPoint`, ...) written only with `DebugSwitches { newSmoothSolver 1; }` at the last iteration | upstream writes them with every mesh write |
| `readCoeffs()` | defaults of `minEdgeLength`, `maxStepLength`, `relStepFrac`, `relTol` kept at pre-port values | with upstream defaults the smoother produced 72 faces with negative face-decomposition tets on the reactor test (castellated input mesh, 100 iters; same 72 with standalone smoothMesh 7d0fba7 on the dumped mesh), snappy then finished with 73 illegal faces; with the pre-port defaults: 0 (results/stage1_summary.md) |
| `readCoeffs()` | `minEdgeLength` default uses the adapter's own global min edge length (same value as upstream `getMeshStats`) | computed at construction |
| `readCoeffs()` | edge/surface file paths are options (`initEdgesFile`, `targetEdgesFile`, `targetSurfacesFile`) | upstream hard-codes `constant/geometry/*.obj` (same defaults) |
| `patchIdsFromDict()` | `smoothingPatches` defaults to all patches when the entry is missing | same as upstream (which sets `(".*")`) |

## Option mapping (`snapControls { solver newSmoothSolver; newSmoothSolverCoeffs { ... } }`)

All upstream option names are unchanged between `39812f2` and `7d0fba7`. Upstream changed four
defaults; **the adapter keeps its pre-port defaults** for them (local deviation, see below):

| Upstream `-option` | Coeffs entry | Adapter default (before and after port) | Upstream default at 7d0fba7 |
|---|---|---|---|
| `centroidalIters` | `centroidalIters` | 1000 | 1000 |
| `relTol` | `relTol` | 0.02 (**now honoured**: before the port it was read but ignored, all iterations always ran) | 0.01 |
| `minEdgeLength` | `minEdgeLength` | 0.5·meshMinEdge | 0.2·meshMinEdge |
| `maxStepLength` | `maxStepLength` | 0.3·minEdgeLength | VGREAT (local step control, #19) |
| `relStepFrac` | `relStepFrac` | 0.5 | 0.3 |
| `totalMinFreeze`, `minAngle`, `maxAngle`, `edgeAngleConstraint`, `faceAngleConstraint` | same | false, 35, 160, true, true | unchanged |
| `smoothingPatches` | `smoothingPatches` (wordRe list) | all | all |
| `internalSmoothingBlendingFraction` | same | 0 | 0 |
| `writeInterval`, `time` | read, unused | | not applicable inside snappy |
| (files) | `initEdgesFile`, `targetEdgesFile`, `targetSurfacesFile` | `constant/geometry/*.obj` | unchanged |

Adapter placeholders with no effect: `intValue`, `userScalar`, `userWord`, `stringList`.

## When snappy calls the smoother (`snapControls/smoothStage`)

| `smoothStage` | Call | Feature edge points |
|---|---|---|
| `afterSnap` | once, after the feature-snap morph iterations; the smoother's displacement goes through snappy's `scaleMesh`, which scales it back where `meshQualityControls` fail | detected (cylinder: 112) |
| `beforeSnap` | once, on the castellated mesh, before the morph iterations (behaviour before this option existed) | 0: castellated points are not on the feature lines (issue 4) |
| `both` (default) | both of the above: best or equal quality on cylinder and reactor (results/stage3_summary.md), ~1.5x smoother time | 0, then detected |

Not used with buffer layers (`CASTELLATEDBUFFERLAYER`), which keep their own call.

## Deferred (current scope: castellation + snap, no layers)

Only matter for boundary layers (kept compiled and mapped, not validated):
`layerPatches`, `layerMaxBlendingFraction`, `layerEdgeLength` (note: also enters
`distanceTolerance = REL_TOL·min(meshMinEdge, layerEdgeLength)`), `layerExpansionRatio`,
`minLayers`, `maxLayers`; snappy buffer-layer path (`CASTELLATEDBUFFERLAYER`).

Other deferred features: `writeInterval`/intermediate writes; restart from saved
`isCornerPoint`/`isFeatureEdgePoint` point fields (read if present in the current time,
untested inside snappy); `targetEdges.obj` workflow (see toDo.txt item 5).

## Parallel

Validated on 6 processors (snappy's own decomposition), cylinder: parallel = serial within
rounding for the core (standalone, same input mesh: max 6.8e-7 vs 6.9 displacement; all copies of
shared points identical); integrated snappyHexMeshMod: same quality as serial for every
`smoothStage`, coupled points match, differences at the level of stock snappy's own serial/parallel
difference. The frozen-point counts in the iteration log still count shared points once per processor.
