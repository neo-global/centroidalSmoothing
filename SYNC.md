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
| `src/smoothMesh.C` | `newSmoothSolver/smoothMesh/smoothMesh.C` | **verbatim** |
| `src/boundaryPointSmoothing.C` | `newSmoothSolver/smoothMesh/boundaryPointSmoothing.C` | **verbatim** |
| `src/orthogonalBoundaryBlending.C` | `newSmoothSolver/smoothMesh/orthogonalBoundaryBlending.C` | **verbatim** |
| `src/smoothMeshCommon.H` | `newSmoothSolver/smoothMesh/smoothMeshCommon.H` | **verbatim** |
| `main()` in `src/smoothMesh.C` | `newSmoothSolverMotionSolver::solve()` + `readCoeffs()` | adapter mirror |

`newSmoothSolverMotionSolver.C` includes the core with
`#define main smoothMeshStandaloneMain` / `#include "smoothMesh.C"` / `#undef main`:
all upstream free functions are compiled into the motion-solver library as-is, and
upstream `main()` becomes an unused function. **To sync**: copy the four files above
from upstream `src/`, then port the diff of upstream `main()` into `solve()`/`readCoeffs()`
(`git diff <old>..<new> -- src/smoothMesh.C`, the hunks after `int main(`).

## Local deviations from upstream

| Where | Deviation | Reason |
|---|---|---|
| core files | none | |
| `solve()` vs `main()` | options read from `newSmoothSolverCoeffs` instead of argList | motion solver API |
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

## Deferred (current scope: castellation + snap, no layers)

Only matter for boundary layers (kept compiled and mapped, not validated):
`layerPatches`, `layerMaxBlendingFraction`, `layerEdgeLength` (note: also enters
`distanceTolerance = REL_TOL·min(meshMinEdge, layerEdgeLength)`), `layerExpansionRatio`,
`minLayers`, `maxLayers`; snappy buffer-layer path (`CASTELLATEDBUFFERLAYER`).

Other deferred features: `writeInterval`/intermediate writes; restart from saved
`isCornerPoint`/`isFeatureEdgePoint` point fields (read if present in the current time,
untested inside snappy); `targetEdges.obj` workflow (see toDo.txt item 5); parallel
validation (stage 4).
