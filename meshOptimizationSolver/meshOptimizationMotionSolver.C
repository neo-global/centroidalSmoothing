/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of centroidalSmoothing, built on OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

\*---------------------------------------------------------------------------*/

// Mesh_smoothing_3 (header only, Eigen) first: no OpenFOAM macro may reach
// Eigen or the vendored sources.
#include "Mesh_smoothing_3/Mesh_smoothing_3.h"
#include "poly_decomposition.h"
#include <deque>
#include <set>
#include <map>
#include <memory>
#include <thread>
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "meshOptimizationMotionSolver.H"
#include "addToRunTimeSelectionTable.H"
#include "syncTools.H"
#include "emptyPolyPatch.H"
#include "pointFields.H"
#include "triSurface.H"
#include "triSurfaceSearch.H"
#include "edgeMesh.H"
#include "treeDataEdge.H"
#include "indexedOctree.H"
#include "cellModel.H"
#include "OSspecific.H"
#include "clockTime.H"
#include "edgeHashes.H"
#include "processorPolyPatch.H"
#include "globalIndex.H"
#include "globalMeshData.H"
#include "unitConversion.H"
#include "motionSmoother.H"
#include "polyMeshTetDecomposition.H"
#include "primitiveMeshTools.H"

// * * * * * * * * * * * * * * Mesh_smoothing_3 adapter * * * * * * * * * * //

namespace meshOptimizationAdapter
{

using Vec = Eigen::Vector3d;
using Shape = Mesh_smoothing_3::Shapes::Base_element_shape_reference<Vec>;
using Range = Mesh_smoothing_3::utils::Contiguous_unsigned_range;

// Sub-tetrahedra of a polyhedron with their own reference shapes:
// local vertex 4t+k = corner k of sub-tetrahedron t
class Poly_shape : public Shape
{
public:
    std::vector<std::array<Vec, 4>> ref;
    unsigned nb_inner_tetrahedra() const override { return unsigned(ref.size()); }
    unsigned nb_vertices() const override { return unsigned(4*ref.size()); }
    unsigned inner_tetrahedra_local_vert(unsigned tet, unsigned k) const override
    {
        return 4*tet + k;
    }
    Vec vertex_reference_coordinates(unsigned v) const override
    {
        return ref[v/4][v%4];
    }
};

// Elements: nodes (standard element order, or 4 per sub-tetrahedron) and
// shape (nullptr: left out)
struct Elements
{
    std::vector<std::vector<std::size_t>> nodes;
    std::vector<Shape const*> shape;
};

class Mesh_wrapper
:
    public Mesh_smoothing_3::helper_structures::Mixed_element_mesh
    <
        std::size_t, std::size_t, Vec, Range
    >
{
public:
    std::vector<Vec>& X;
    Elements const& elems;

    Mesh_wrapper(std::vector<Vec>& x, Elements const& e)
    :
        X(x),
        elems(e)
    {
        this->assemble();
    }

    std::size_t nb_vertices() const override { return X.size(); }
    Vec vertex_coordinates(std::size_t v) const override { return X[v]; }
    void set_new_vertex_coordinates(std::size_t v, Vec p) override { X[v] = p; }
    Range input_cell_range() const override
    {
        return Range{0, elems.nodes.size()};
    }
    std::size_t get_cell_vertex(std::size_t c, unsigned i) const override
    {
        return elems.nodes[c][i];
    }
    Shape const* get_element_shape(std::size_t c) const override
    {
        return elems.shape[c];
    }
};

struct Boundary_wrapper
{
    using Face_descriptor = std::size_t;
    using Normal_3 = Vec;
    using Surface_patch_index = unsigned;

    std::vector<std::vector<std::size_t>> faces;
    std::vector<unsigned> patch;

    std::size_t nb_faces() const { return faces.size(); }
    Range face_range() const { return Range{0, faces.size()}; }
    unsigned patch_id(std::size_t f) const { return patch[f]; }
    std::size_t nb_face_vertices(std::size_t f) const { return faces[f].size(); }
    std::vector<std::size_t> const& face_vertices(std::size_t f) const
    {
        return faces[f];
    }
};

struct Edge_wrapper
{
    using Edge_descriptor = std::size_t;
    using Curve_index = unsigned;

    std::vector<std::array<std::size_t, 2>> edges;
    // Per edge: 0 whole edge mesh, c + 1 feature line c
    std::vector<unsigned> curve;

    std::size_t nb_edges() const { return edges.size(); }
    Range edge_range() const { return Range{0, edges.size()}; }
    unsigned curve_id(std::size_t e) const { return curve[e]; }
    std::size_t edge_vertex(std::size_t e, unsigned i) const
    {
        return edges[e][i];
    }
};

using Smoother =
    Mesh_smoothing_3::Mesh_smoother<Mesh_wrapper, Boundary_wrapper, Edge_wrapper>;

// Target (surface region set or feature line) of a point from those of its
// faces or edges: labelMin none, -1 several (whole surface / edge mesh)
struct targetCombineOp
{
    void operator()(Foam::label& x, const Foam::label y) const
    {
        if (y == Foam::labelMin || x == y)
        {
            return;
        }
        x = (x == Foam::labelMin ? y : -1);
    }
};

} // End namespace meshOptimizationAdapter


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(meshOptimizationMotionSolver, 0);

    addToRunTimeSelectionTable
    (
        displacementMotionSolver,
        meshOptimizationMotionSolver,
        dictionary
    );

    addToRunTimeSelectionTable
    (
        displacementMotionSolver,
        meshOptimizationMotionSolver,
        displacement
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::meshOptimizationMotionSolver::meshOptimizationMotionSolver
(
    const polyMesh& mesh,
    const IOdictionary& dict
)
:
    displacementMotionSolver(mesh, dict, typeName)
{
    readCoeffs();
}


Foam::meshOptimizationMotionSolver::meshOptimizationMotionSolver
(
    const polyMesh& mesh,
    const IOdictionary& dict,
    const pointVectorField& pointDisplacement,
    const pointIOField& points0
)
:
    displacementMotionSolver(mesh, dict, pointDisplacement, points0, typeName)
{
    readCoeffs();
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::meshOptimizationMotionSolver::readCoeffs()
{
    const dictionary& dict = coeffDict();

    maxIter_ = dict.getOrDefault<label>("maxIter", 100);
    maxLbfgsIter_ = dict.getOrDefault<label>("maxLbfgsIter", 500);
    minIter_ = dict.getOrDefault<label>("minIter", 0);
    lbfgsDelta_ = dict.getOrDefault<scalar>("lbfgsDelta", -1);
    lbfgsGEpsilon_ = dict.getOrDefault<scalar>("lbfgsGEpsilon", -1);

    optimizationMode_ =
        dict.getOrDefault<word>("optimizationMode", "untangling");
    if
    (
        optimizationMode_ != "untangling"
     && optimizationMode_ != "maxMinQuality"
    )
    {
        FatalIOErrorInFunction(dict)
            << "optimizationMode " << optimizationMode_
            << " unknown; valid: untangling maxMinQuality"
            << exit(FatalIOError);
    }

    cellDecomposition_ =
        dict.getOrDefault<word>("cellDecomposition", "polyhedral");
    if (cellDecomposition_ != "mixed" && cellDecomposition_ != "polyhedral")
    {
        FatalIOErrorInFunction(dict)
            << "cellDecomposition " << cellDecomposition_
            << " unknown; valid: mixed polyhedral"
            << exit(FatalIOError);
    }

    polyReference_ = dict.getOrDefault<word>("polyReference", "input");
    if (polyReference_ != "input" && polyReference_ != "regular")
    {
        FatalIOErrorInFunction(dict)
            << "polyReference " << polyReference_
            << " unknown; valid: input regular"
            << exit(FatalIOError);
    }

    polyHeight_ = dict.getOrDefault<word>("polyHeight", "distance");
    if
    (
        polyHeight_ != "distance"
     && polyHeight_ != "normal"
     && polyHeight_ != "apothem"
    )
    {
        FatalIOErrorInFunction(dict)
            << "polyHeight " << polyHeight_
            << " unknown; valid: distance normal apothem"
            << exit(FatalIOError);
    }

    minValidEdgeLength_ =
        dict.getOrDefault<scalar>("minValidEdgeLength", -1);
    boundarySmoothing_ = dict.getOrDefault<bool>("boundarySmoothing", true);
    useSnappyFeatures_ = dict.getOrDefault<bool>("useSnappyFeatures", true);
    projectBoundary_ = dict.getOrDefault<bool>("projectBoundary", true);
    boundaryWeight_ = dict.getOrDefault<scalar>("boundaryWeight", 0.01);
    featureTolerance_ = dict.getOrDefault<scalar>("featureTolerance", 0.1);

    targetSurfacesFileName_ =
        dict.getOrDefault<fileName>
        (
            "targetSurfacesFile",
            "constant/geometry/targetSurfaces.obj"
        );
    initEdgesFileName_ =
        dict.getOrDefault<fileName>
        (
            "initEdgesFile",
            "constant/geometry/initEdges.obj"
        );
    targetEdgesFileName_ =
        dict.getOrDefault<fileName>
        (
            "targetEdgesFile",
            "constant/geometry/targetEdges.obj"
        );

    nThreads_ = dict.getOrDefault<label>("nThreads", 0);
    verbose_ = dict.getOrDefault<bool>("verbose", false);
    qualityGuard_ = dict.getOrDefault<bool>("qualityGuard", true);
    guardFaceTets_ = dict.getOrDefault<bool>("guardFaceTets", true);
    hexCornerTets_ = dict.getOrDefault<word>("hexCornerTets", "none");
    concaveReference_ =
        dict.getOrDefault<word>("concaveReference", "input");
    if (concaveReference_ != "input" && concaveReference_ != "regular")
    {
        FatalIOErrorInFunction(dict)
            << "concaveReference " << concaveReference_
            << " (input or regular)" << exit(FatalIOError);
    }
    concaveTolerance_ = dict.getOrDefault<scalar>("concaveTolerance", 1e-3);
    if
    (
        hexCornerTets_ != "none"
     && hexCornerTets_ != "boundary"
     && hexCornerTets_ != "all"
    )
    {
        FatalIOErrorInFunction(dict)
            << "hexCornerTets " << hexCornerTets_
            << " (none, boundary or all)" << exit(FatalIOError);
    }
    boundarySkewnessAsInternal_ =
        dict.getOrDefault<bool>("boundarySkewnessAsInternal", true);
    patchMatching_ = dict.getOrDefault<bool>("patchMatching", true);
    curveMatching_ = dict.getOrDefault<bool>("curveMatching", true);
    curveSplitAngle_ = dict.getOrDefault<scalar>("curveSplitAngle", 45);
    parallelMode_ = dict.getOrDefault<word>("parallelMode", "seams");
    if (parallelMode_ != "seams" && parallelMode_ != "gather")
    {
        FatalIOErrorInFunction(dict)
            << "parallelMode " << parallelMode_
            << " unknown; valid: seams gather"
            << exit(FatalIOError);
    }
    seamLayers_ = dict.getOrDefault<label>("seamLayers", 3);

    Info<< typeName << " coefficients:" << nl
        << "    maxIter = " << maxIter_ << nl
        << "    maxLbfgsIter = " << maxLbfgsIter_ << nl
        << "    minIter = " << minIter_ << nl
        << "    lbfgsDelta = " << lbfgsDelta_ << nl
        << "    lbfgsGEpsilon = " << lbfgsGEpsilon_ << nl
        << "    optimizationMode = " << optimizationMode_ << nl
        << "    cellDecomposition = " << cellDecomposition_ << nl
        << "    polyReference = " << polyReference_ << nl
        << "    polyHeight = " << polyHeight_ << nl
        << "    minValidEdgeLength = "
        << (minValidEdgeLength_ > 0 ? Foam::name(minValidEdgeLength_) : "auto")
        << nl
        << "    boundarySmoothing = " << boundarySmoothing_ << nl
        << "    useSnappyFeatures = " << useSnappyFeatures_ << nl
        << "    projectBoundary = " << projectBoundary_ << nl
        << "    boundaryWeight = " << boundaryWeight_ << nl
        << "    featureTolerance = " << featureTolerance_ << nl
        << "    nThreads = " << nThreads_ << nl
        << "    qualityGuard = " << qualityGuard_ << nl
        << "    guardFaceTets = " << guardFaceTets_ << nl
        << "    hexCornerTets = " << hexCornerTets_ << nl
        << "    concaveReference = " << concaveReference_
        << " (concaveTolerance " << concaveTolerance_ << ")" << nl
        << "    boundarySkewnessAsInternal = " << boundarySkewnessAsInternal_
        << nl
        << "    patchMatching = " << patchMatching_ << nl
        << "    curveMatching = " << curveMatching_ << nl
        << "    curveSplitAngle = " << curveSplitAngle_ << nl
        << "    parallelMode = " << parallelMode_ << nl
        << "    seamLayers = " << seamLayers_ << nl

        << "    verbose = " << verbose_ << endl;
}


Foam::labelList Foam::meshOptimizationMotionSolver::patchIdsFromDict
(
    const word& entryName
) const
{
    const polyBoundaryMesh& patches = mesh().boundaryMesh();
    if (coeffDict().found(entryName))
    {
        const wordReList patterns(coeffDict().lookup(entryName));
        return patches.patchSet(patterns).sortedToc();
    }
    return identity(patches.size());
}


Foam::dictionary Foam::meshOptimizationMotionSolver::meshQualityDict() const
{
    // snappyHexMesh's usual values, then system/snappyHexMeshDict's
    // meshQualityControls, then the coefficients' meshQualityControls
    dictionary dict;
    dict.add("maxNonOrtho", 65);
    dict.add("maxBoundarySkewness", 20);
    dict.add("maxInternalSkewness", 4);
    dict.add("maxConcave", 80);
    dict.add("minVol", 1e-13);
    dict.add("minTetQuality", 1e-15);
    dict.add("minArea", -1);
    dict.add("minTwist", 0.02);
    dict.add("minDeterminant", 0.001);
    dict.add("minFaceWeight", 0.02);
    dict.add("minVolRatio", 0.01);
    dict.add("minTriangleTwist", -1);

    const Time& runTime = mesh().time();
    IOobject io
    (
        "snappyHexMeshDict",
        runTime.system(),
        runTime,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        IOobject::NO_REGISTER
    );
    if (io.typeHeaderOk<IOdictionary>(true))
    {
        const IOdictionary shm(io);
        const dictionary* qPtr = shm.findDict("meshQualityControls");
        if (qPtr)
        {
            dict.merge(*qPtr);
        }
    }
    const dictionary* qPtr = coeffDict().findDict("meshQualityControls");
    if (qPtr)
    {
        dict.merge(*qPtr);
    }
    return dict;
}


Foam::fileName Foam::meshOptimizationMotionSolver::caseFile
(
    const fileName& name
) const
{
    // Relative to the case root (in parallel: the undecomposed case), not to
    // the working directory, as newSmoothSolver
    fileName f(name);
    f.expand();
    return (f.isAbsolute() ? f : mesh().time().globalPath()/f);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::meshOptimizationMotionSolver::solve()
{
    using namespace meshOptimizationAdapter;

    clockTime timer;

    const polyMesh& mesh = this->mesh();
    const polyBoundaryMesh& patches = mesh.boundaryMesh();
    const label nPoints = mesh.nPoints();
    const pointField start(curPoints());

    Info<< nl << typeName << ": " << returnReduce(mesh.nCells(), sumOp<label>())
        << " cells, " << returnReduce(nPoints, sumOp<label>()) << " points"
        << endl;

    if (maxIter_ <= 0)
    {
        // (Mesh_smoothing_3 runs at least one outer iteration)
        Info<< "    maxIter " << maxIter_ << ": no smoothing" << endl;
        return;
    }

    // OpenMP threads of a pass: nThreads, or by default all cores (serial,
    // or the problem gathered on the master: the other ranks sleep) or the
    // cores shared by the ranks (each rank smoothing its own part)
    auto setThreads = [&](const bool perRank)
    {
        #ifdef _OPENMP
        label n = nThreads_;
        if (n <= 0)
        {
            n =
            (
                perRank
              ? max(label(1), label(omp_get_num_procs())/Pstream::nProcs())
              : label(omp_get_num_procs())
            );
        }
        omp_set_num_threads(n);
        Info<< "    OpenMP threads: " << n << (perRank ? " per rank" : "")
            << endl;
        #endif
    };

    // Shortest edge at each point
    scalarField pointMinEdge(nPoints, GREAT);
    {
        const edgeList& edges = mesh.edges();
        forAll(edges, edgei)
        {
            const edge& e = edges[edgei];
            const scalar l = e.mag(start);
            pointMinEdge[e[0]] = min(pointMinEdge[e[0]], l);
            pointMinEdge[e[1]] = min(pointMinEdge[e[1]], l);
        }
        syncTools::syncPointList(mesh, pointMinEdge, minEqOp<scalar>(), GREAT);
    }
    const scalar meshMinEdge = gMin(pointMinEdge);


    // ---- Point classification

    enum pointKind : label
    {
        FROZEN = -1,    // not moved
        FREE = 0,       // interior
        SURFACE = 1,    // slides on the target surface
        FEATURE = 2     // slides along the target edge mesh
    };

    labelList kind(nPoints, FREE);
    // Points of feature lines (feature edge points and corners)
    boolList onFeatureLine(nPoints, false);

    const labelHashSet smoothingPatches(patchIdsFromDict("smoothingPatches"));
    {
        boolList onSmoothing(nPoints, false);
        boolList onOther(nPoints, false);
        forAll(patches, patchi)
        {
            const polyPatch& pp = patches[patchi];
            if (isA<processorPolyPatch>(pp))
            {
                // Points shared by processors are smoothed: the problem is
                // solved on the master with them merged. Their kind comes
                // from the other patches on any processor (synced below).
                continue;
            }
            const bool smooth =
                !pp.coupled()
             && !isA<emptyPolyPatch>(pp)
             && smoothingPatches.found(patchi);
            for (const label pointi : pp.meshPoints())
            {
                (smooth ? onSmoothing : onOther)[pointi] = true;
            }
        }
        syncTools::syncPointList(mesh, onSmoothing, orEqOp<bool>(), false);
        syncTools::syncPointList(mesh, onOther, orEqOp<bool>(), false);
        forAll(kind, pointi)
        {
            if (onOther[pointi])
            {
                kind[pointi] = FROZEN;
            }
            else if (onSmoothing[pointi])
            {
                kind[pointi] = (boundarySmoothing_ ? SURFACE : FROZEN);
            }
        }
    }

    // Targets of the boundary points
    autoPtr<triSurface> surfPtr;
    autoPtr<triSurfaceSearch> surfSearchPtr;
    autoPtr<edgeMesh> edgesPtr;
    autoPtr<indexedOctree<treeDataEdge>> edgeTreePtr;
    boolList edgeMeshCorner;

    bool doBoundary = boundarySmoothing_;
    if (doBoundary)
    {
        const fileName surfFile(caseFile(targetSurfacesFileName_));
        if (!isFile(surfFile))
        {
            WarningInFunction
                << "Target surface file " << surfFile << " not found:"
                << " boundary points are frozen" << nl << endl;
            doBoundary = false;
        }
        else
        {
            surfPtr.reset(new triSurface(surfFile));
            surfSearchPtr.reset(new triSurfaceSearch(surfPtr()));
            surfSearchPtr().tree();          // built here, not in a query
            surfPtr().faceNormals();
            Info<< "    target surface " << surfFile << ": "
                << surfPtr().size() << " triangles" << endl;
        }

        fileName edgeFile(caseFile(targetEdgesFileName_));
        if (!isFile(edgeFile))
        {
            edgeFile = caseFile(initEdgesFileName_);
        }
        if (doBoundary && isFile(edgeFile))
        {
            edgesPtr.reset(new edgeMesh(edgeFile));
            const edgeMesh& em = edgesPtr();
            treeBoundBox bb(em.points());
            bb.inflate(1e-4);
            edgeTreePtr.reset
            (
                new indexedOctree<treeDataEdge>
                (
                    treeDataEdge(false, em.edges(), em.points()),
                    bb,
                    8,
                    10,
                    3.0
                )
            );
            edgeMeshCorner.setSize(em.points().size());
            forAll(edgeMeshCorner, i)
            {
                edgeMeshCorner[i] = (em.pointEdges()[i].size() != 2);
            }
            Info<< "    target edges " << edgeFile << ": "
                << em.edges().size() << " edges" << endl;
        }
        else if (doBoundary)
        {
            Info<< "    no target edge mesh: feature points are frozen"
                << endl;
        }
    }
    if (!doBoundary)
    {
        forAll(kind, pointi)
        {
            if (kind[pointi] == SURFACE)
            {
                kind[pointi] = FROZEN;
            }
        }
    }

    // ---- Patch matching and curve ids (as geogram_smooth_patch_matched of
    // fprotais/Mesh_optimization): a boundary face is pulled to the target
    // surface regions of its own patch, a feature edge to its own feature
    // line; -1: the whole surface / edge mesh

    labelList patchTarget(patches.size(), -1);
    std::vector<std::unique_ptr<triSurface>> targetSurfs;
    std::vector<std::unique_ptr<triSurfaceSearch>> targetSearch;
    if (doBoundary && patchMatching_)
    {
        const triSurface& surf = surfPtr();
        const auto& regions = surf.patches();
        const dictionary* mapDict = coeffDict().findDict("patchRegions");
        HashTable<label, word> setIndex;
        for (const label patchi : smoothingPatches.sortedToc())
        {
            const polyPatch& pp = patches[patchi];
            if (pp.coupled() || isA<emptyPolyPatch>(pp))
            {
                continue;
            }
            boolList inSet(regions.size(), false);
            if (mapDict && mapDict->found(pp.name()))
            {
                const wordRes names(mapDict->get<wordRes>(pp.name()));
                forAll(regions, r)
                {
                    inSet[r] = names.match(regions[r].name());
                }
            }
            else
            {
                forAll(regions, r)
                {
                    const word& rn = regions[r].name();
                    inSet[r] =
                        rn == pp.name() || pp.name().ends_with("_" + rn);
                }
            }
            word key;
            forAll(inSet, r)
            {
                if (inSet[r])
                {
                    key += (key.empty() ? "" : " ") + regions[r].name();
                }
            }
            if (key.empty())
            {
                Info<< "    patch " << pp.name() << ": no surface region"
                    << " of that name, whole surface" << endl;
                continue;
            }
            if (!setIndex.found(key))
            {
                boolList include(surf.size(), false);
                forAll(surf, facei)
                {
                    include[facei] = inSet[surf[facei].region()];
                }
                targetSurfs.emplace_back
                (
                    new triSurface(surf.subsetMesh(include))
                );
                targetSearch.emplace_back
                (
                    new triSurfaceSearch(*targetSurfs.back())
                );
                targetSearch.back()->tree();
                targetSurfs.back()->faceNormals();
                setIndex.insert(key, label(targetSurfs.size()) - 1);
            }
            patchTarget[patchi] = setIndex[key];
            Info<< "    patch " << pp.name() << ": surface regions (" << key
                << "), " << targetSurfs[patchTarget[patchi]]->size()
                << " triangles" << endl;
        }
    }

    // Surface target of each boundary point (labelMin: none)
    labelList pointTarget(nPoints, labelMin);
    for (const label patchi : smoothingPatches)
    {
        const polyPatch& pp = patches[patchi];
        if (pp.coupled() || isA<emptyPolyPatch>(pp))
        {
            continue;
        }
        for (const label pointi : pp.meshPoints())
        {
            targetCombineOp()(pointTarget[pointi], patchTarget[patchi]);
        }
    }
    syncTools::syncPointList(mesh, pointTarget, targetCombineOp(), labelMin);

    auto surfaceTree = [&](const label t) -> const indexedOctree<treeDataTriSurface>&
    {
        return (t >= 0 ? targetSearch[t]->tree() : surfSearchPtr().tree());
    };

    // Feature lines of the edge mesh
    labelList edgeCurve;
    std::vector<std::unique_ptr<indexedOctree<treeDataEdge>>> curveTrees;
    if (doBoundary && edgesPtr && curveMatching_)
    {
        const edgeMesh& em = edgesPtr();
        const edgeList& es = em.edges();
        const pointField& ep = em.points();
        const labelListList& pe = em.pointEdges();
        const scalar cosSplit = Foam::cos(degToRad(curveSplitAngle_));

        // A line goes on through a point with two edges turning by less
        // than curveSplitAngle
        auto goesOn = [&](const label pointi)
        {
            if (pe[pointi].size() != 2)
            {
                return false;
            }
            const vector t0 =
                ep[es[pe[pointi][0]].otherVertex(pointi)] - ep[pointi];
            const vector t1 =
                ep[es[pe[pointi][1]].otherVertex(pointi)] - ep[pointi];
            const scalar m = mag(t0)*mag(t1);
            return m > VSMALL && -(t0 & t1)/m >= cosSplit;
        };

        edgeCurve.setSize(es.size(), -1);
        label nCurves = 0;
        forAll(es, edge0)
        {
            if (edgeCurve[edge0] >= 0)
            {
                continue;
            }
            DynamicList<label> stack(1, edge0);
            edgeCurve[edge0] = nCurves;
            while (stack.size())
            {
                const label edgei = stack.back();
                stack.pop_back();
                for (const label pointi : {es[edgei].first(), es[edgei].second()})
                {
                    if (!goesOn(pointi))
                    {
                        continue;
                    }
                    for (const label edge2 : pe[pointi])
                    {
                        if (edgeCurve[edge2] < 0)
                        {
                            edgeCurve[edge2] = nCurves;
                            stack.append(edge2);
                        }
                    }
                }
            }
            ++nCurves;
        }

        const labelListList curveEdges(invertOneToMany(nCurves, edgeCurve));
        // (a straight line has a flat box: grown by a fraction of the whole)
        const scalar bbGrow = 1e-6*mag(treeBoundBox(ep).span());
        forAll(curveEdges, c)
        {
            DynamicList<point> cp;
            for (const label edgei : curveEdges[c])
            {
                cp.append(ep[es[edgei].first()]);
                cp.append(ep[es[edgei].second()]);
            }
            treeBoundBox bb(cp);
            bb.inflate(1e-4);
            bb.grow(bbGrow);
            curveTrees.emplace_back
            (
                new indexedOctree<treeDataEdge>
                (
                    treeDataEdge(false, es, ep, curveEdges[c]),
                    bb,
                    8,
                    10,
                    3.0
                )
            );
        }
        Info<< "    feature lines: " << nCurves << " (split at corners"
            << " turning more than " << curveSplitAngle_ << " deg)" << endl;
    }

    // Nearest point on feature line c (-1 or none: on the whole edge mesh)
    auto edgeNearest = [&](const point& p, const label c) -> pointIndexHit
    {
        if (c >= 0 && c < label(curveTrees.size()))
        {
            const indexedOctree<treeDataEdge>& tree = *curveTrees[c];
            pointIndexHit hit = tree.findNearest(p, GREAT);
            if (hit.hit())
            {
                hit.setIndex(tree.shapes().objectIndex(hit.index()));
            }
            return hit;
        }
        return edgeTreePtr().findNearest(p, GREAT);
    };

    // Distance of a point to the edge mesh and to its nearest corner
    auto edgeMeshDist = [&](const point& pt, scalar& cornerDist)
    {
        const edgeMesh& em = edgesPtr();
        const pointIndexHit hit = edgeTreePtr().findNearest(pt, GREAT);
        cornerDist = GREAT;
        if (hit.hit())
        {
            const edge& e = em.edges()[hit.index()];
            // (not "for (i : e)": edge::end() is its last point in C++20)
            for (const label i : {e.first(), e.second()})
            {
                if (edgeMeshCorner[i])
                {
                    cornerDist = min(cornerDist, mag(em.points()[i] - pt));
                }
            }
            return mag(hit.point() - pt);
        }
        return GREAT;
    };

    if (doBoundary)
    {
        const pointScalarField* fcPtr =
        (
            useSnappyFeatures_
          ? mesh.findObject<pointScalarField>("snappyFeatureConstraint")
          : nullptr
        );
        if (fcPtr && fcPtr->size() != nPoints)
        {
            WarningInFunction
                << "snappyFeatureConstraint has " << fcPtr->size()
                << " values for " << nPoints << " points: not used" << endl;
            fcPtr = nullptr;
        }
        if (fcPtr)
        {
            Info<< "    feature edge and corner points from snappyHexMesh"
                << " (snappyFeatureConstraint)" << endl;
        }

        label nOffSurface = 0;
        forAll(kind, pointi)
        {
            if (kind[pointi] != SURFACE)
            {
                continue;
            }

            // snappy: 2 feature edge, 3 feature point, -1 point of a patch
            // snappy does not snap (classified by distance, as without
            // snappy)
            const scalar fc = (fcPtr ? (*fcPtr)[pointi] : -1);
            if (fc > -0.5)
            {
                const label n = label(fc + 0.5);
                if (n == 3)
                {
                    kind[pointi] = FROZEN;
                    onFeatureLine[pointi] = true;
                }
                else if (n == 2)
                {
                    kind[pointi] = (edgesPtr ? FEATURE : FROZEN);
                    onFeatureLine[pointi] = true;
                }
            }
            else
            {
                // Not snapped by snappy (or no snappy classification): only
                // a point already on the target surface may slide on it (a
                // point of e.g. a far field or symmetry patch must not be
                // pulled onto the surface)
                const scalar tol = featureTolerance_*pointMinEdge[pointi];
                const pointIndexHit hit =
                    surfaceTree(pointTarget[pointi])
                   .findNearest(start[pointi], GREAT);
                if (!hit.hit() || mag(hit.point() - start[pointi]) > tol)
                {
                    kind[pointi] = FROZEN;
                    ++nOffSurface;
                    continue;
                }
                if (edgesPtr)
                {
                    scalar cornerDist;
                    const scalar d = edgeMeshDist(start[pointi], cornerDist);
                    if (cornerDist < tol)
                    {
                        kind[pointi] = FROZEN;
                        onFeatureLine[pointi] = true;
                    }
                    else if (d < tol)
                    {
                        kind[pointi] = FEATURE;
                        onFeatureLine[pointi] = true;
                    }
                }
            }
        }
        Info<< "    boundary points not on the target surface (frozen): "
            << returnReduce(nOffSurface, sumOp<label>()) << endl;
    }

    // Coupled points: every copy is classified from the same synced data
    // (patch membership, snappyFeatureConstraint, coordinates), so the
    // kinds agree; a FROZEN copy would win
    syncTools::syncPointList(mesh, kind, minEqOp<label>(), label(FREE));


    // Feature line of each feature point (labelMin: none, -1: several), from
    // the first pass
    labelList featurePointCurve(nPoints, labelMin);

    // ---- One smoothing pass from the positions start with the point kinds
    // kind (shadowing the solver's): gather: the problem of all processors
    // solved on the master; otherwise each processor its own part (the
    // caller freezes the processor points). Returns the new point positions.
    auto smoothPass = [&]
    (
        const pointField& start,
        const labelList& kind,
        const bool gather,
        const bool setPointCurve
    ) -> pointField
    {
        // ---- Elements

        std::vector<Vec> X(nPoints);
        std::vector<poly_decomposition::P3> P(nPoints);
        forAll(start, pointi)
        {
            const point& p = start[pointi];
            X[pointi] = Vec(p.x(), p.y(), p.z());
            P[pointi] = {p.x(), p.y(), p.z()};
        }

        poly_decomposition::Options popt;
        popt.regular = (polyReference_ == "regular");
        popt.normalHeight = (polyHeight_ == "normal");
        popt.apothemHeight = (polyHeight_ == "apothem");
        // Concave cells (at the start): the input reference keeps them so
        poly_decomposition::Options poptConcave(popt);
        poptConcave.regular = (concaveReference_ == "regular");
        label nConcaveRef = 0;
        auto isConcave = [&](const label celli)
        {
            const cell& c = mesh.cells()[celli];
            const faceList& fcs = mesh.faces();
            List<point> fC(c.size());
            List<vector> fN(c.size());
            forAll(c, i)
            {
                fC[i] = fcs[c[i]].centre(start);
                fN[i] = vector(normalised(fcs[c[i]].areaNormal(start)));
                if (mesh.faceOwner()[c[i]] != celli)
                {
                    fN[i] = -fN[i];
                }
            }
            forAll(c, i)
            {
                forAll(c, j)
                {
                    if
                    (
                        i != j
                     && (vector(normalised(fC[j] - fC[i])) & fN[i])
                      > concaveTolerance_
                    )
                    {
                        return true;
                    }
                }
            }
            return false;
        };

        Mesh_smoothing_3::Shapes::VTK_TETRAHEDRON<Vec> tetRef;
        Mesh_smoothing_3::Shapes::VTK_HEXAHEDRON<Vec> hexRef;
        Mesh_smoothing_3::Shapes::VTK_PYRAMID<Vec> pyrRef;
        Mesh_smoothing_3::Shapes::VTK_WEDGE<Vec> wedgeRef;

        const cellModel& hex = cellModel::ref(cellModel::HEX);
        const cellModel& prism = cellModel::ref(cellModel::PRISM);
        const cellModel& pyr = cellModel::ref(cellModel::PYR);
        const cellModel& tet = cellModel::ref(cellModel::TET);

        const bool mixed = (cellDecomposition_ == "mixed");
        const cellShapeList& shapes = mesh.cellShapes();
        const labelListList& cellPoints = mesh.cellPoints();
        const cellList& cells = mesh.cells();
        const faceList& faces = mesh.faces();
        const labelList& owner = mesh.faceOwner();

        Elements elems;
        elems.nodes.resize(mesh.nCells());
        elems.shape.assign(mesh.nCells(), nullptr);
        std::vector<Poly_shape> polys(mesh.nCells());
        // (virtual vertex, weights)
        std::vector<std::pair<std::size_t, poly_decomposition::Weights>> virtuals;
        // Virtual vertex of each face centre (-1: none yet)
        labelList faceVirtual(mesh.nFaces(), -1);

        // Standard element of a cell: its reference shape, nullptr if none
        auto standardShape = [&](const cellModel& m) -> Shape*
        {
            if (&m == &hex) return &hexRef;
            if (&m == &prism) return &wedgeRef;
            if (&m == &pyr) return &pyrRef;
            if (&m == &tet) return &tetRef;
            return nullptr;
        };

        // Orientation vote per standard element type: sign of the corner
        // tetrahedra of the (non inverted) reference decomposition
        label voteHex = 0, votePrism = 0, votePyr = 0, voteTet = 0;

        label nStandard = 0, nPoly = 0, nSkipped = 0;
        label nSubTets = 0, nNonPositive = 0, nPolyNonPositive = 0;
        label nCornerHex = 0;

        forAll(cells, celli)
        {
            bool anyFree = false;
            for (const label pointi : cellPoints[celli])
            {
                if (kind[pointi] != FROZEN)
                {
                    anyFree = true;
                    break;
                }
            }
            if (!anyFree)
            {
                ++nSkipped;
                continue;
            }

            const cellShape& cs = shapes[celli];
            Shape* ref = (mixed ? standardShape(cs.model()) : nullptr);
            if (ref)
            {
                auto& nodes = elems.nodes[celli];
                nodes.assign(cs.begin(), cs.end());
                elems.shape[celli] = ref;
                ++nStandard;

                scalar vol = 0;
                for (unsigned t = 0; t < ref->nb_inner_tetrahedra(); ++t)
                {
                    const Vec p0 = X[nodes[ref->inner_tetrahedra_local_vert(t, 0)]];
                    const Vec e1 = X[nodes[ref->inner_tetrahedra_local_vert(t, 1)]] - p0;
                    const Vec e2 = X[nodes[ref->inner_tetrahedra_local_vert(t, 2)]] - p0;
                    const Vec e3 = X[nodes[ref->inner_tetrahedra_local_vert(t, 3)]] - p0;
                    vol += e1.cross(e2).dot(e3);
                }
                const label s = (vol > 0 ? 1 : (vol < 0 ? -1 : 0));
                if (ref == &hexRef) voteHex += s;
                else if (ref == &wedgeRef) votePrism += s;
                else if (ref == &pyrRef) votePyr += s;
                else voteTet += s;
                continue;
            }

            // Polyhedron: faces oriented outward (OpenFOAM face normals point out
            // of the owner)
            std::vector<std::vector<std::size_t>> cellFaces;
            cellFaces.reserve(cells[celli].size());
            for (const label facei : cells[celli])
            {
                const face& f = faces[facei];
                std::vector<std::size_t> fv(f.begin(), f.end());
                if (owner[facei] != celli)
                {
                    std::reverse(fv.begin(), fv.end());
                }
                cellFaces.push_back(std::move(fv));
            }

            const poly_decomposition::Decomposition dec =
                poly_decomposition::polyhedron
                (
                    cellFaces,
                    P,
                    (
                        poptConcave.regular != popt.regular
                     && isConcave(celli)
                     && ++nConcaveRef
                      ? poptConcave
                      : popt
                    )
                );

            ++nPoly;
            nNonPositive += label(dec.nbNonPositive);
            nPolyNonPositive += (dec.nbNonPositive > 0);

            // Virtual centres appended to the vertices: centres 0..nFaces-1 are
            // the face centres (in the order of cells[celli]), shared by the
            // two cells of a face (the weights do not depend on the face
            // orientation), the last one the cell centre
            const labelList& cFaces = cells[celli];
            std::vector<std::size_t> centreVertex(dec.centres.size());
            for (label k = 0; k < label(dec.centres.size()); ++k)
            {
                const label facei = (k < cFaces.size() ? cFaces[k] : -1);
                if (facei >= 0 && faceVirtual[facei] >= 0)
                {
                    centreVertex[k] = std::size_t(faceVirtual[facei]);
                    continue;
                }
                const auto& w = dec.centres[k];
                Vec p = Vec::Zero();
                for (const auto& nw : w)
                {
                    p += nw.second*X[nw.first];
                }
                centreVertex[k] = X.size();
                if (facei >= 0)
                {
                    faceVirtual[facei] = label(X.size());
                }
                virtuals.push_back({X.size(), w});
                X.push_back(p);
            }

            auto& nodes = elems.nodes[celli];
            Poly_shape& ps = polys[celli];
            for (const auto& t : dec.simplices)
            {
                std::array<Vec, 4> r;
                for (int k = 0; k < 4; ++k)
                {
                    nodes.push_back
                    (
                        t.corner[k] >= 0
                      ? std::size_t(t.corner[k])
                      : centreVertex[std::size_t(-1 - t.corner[k])]
                    );
                    r[k] = Vec(t.ref[k][0], t.ref[k][1], t.ref[k][2]);
                }
                ps.ref.push_back(r);
            }
            nSubTets += label(dec.simplices.size());

            // Corner tetrahedra of a hex (as the standard element): the
            // face-centre sub-tetrahedra of a cell wrapped around a convex
            // edge (a corner above 180 deg) stay valid, its corner tet does
            // not. Reference: right angles, the input edge lengths
            if
            (
                hexCornerTets_ != "none"
             && &cs.model() == &hex
             && (
                    hexCornerTets_ == "all"
                 || [&]()
                    {
                        for (const label facei : cFaces)
                        {
                            if (!mesh.isInternalFace(facei))
                            {
                                const polyPatch& pp =
                                    patches[patches.whichPatch(facei)];
                                if (!pp.coupled()) return true;
                            }
                        }
                        return false;
                    }()
                )
            )
            {
                // (corner, its x, y and z neighbours) in the hex model
                static const int corner[8][4] =
                {
                    {0,1,3,4}, {1,2,0,5}, {2,3,1,6}, {3,0,2,7},
                    {4,7,5,0}, {5,4,6,1}, {6,5,7,2}, {7,6,4,3}
                };
                // Orientation of the cell shape's node order
                scalar vol = 0;
                for (const auto& c : corner)
                {
                    const Vec p0 = X[cs[c[0]]];
                    vol +=
                        (X[cs[c[1]]] - p0).cross(X[cs[c[2]]] - p0)
                       .dot(X[cs[c[3]]] - p0);
                }
                for (const auto& c : corner)
                {
                    int n[4] = {c[0], c[1], c[2], c[3]};
                    if (vol < 0)
                    {
                        std::swap(n[1], n[2]);
                    }
                    std::array<Vec, 4> r;
                    r[0] = Vec::Zero();
                    for (int k = 1; k < 4; ++k)
                    {
                        Vec e = Vec::Zero();
                        e[k - 1] = (X[cs[n[k]]] - X[cs[n[0]]]).norm();
                        r[k] = e;
                    }
                    for (int k = 0; k < 4; ++k)
                    {
                        nodes.push_back(std::size_t(cs[n[k]]));
                    }
                    ps.ref.push_back(r);
                }
                nSubTets += 8;
                ++nCornerHex;
            }

            if (!ps.ref.empty())
            {
                elems.shape[celli] = &ps;
            }
        }

        reduce(voteHex, sumOp<label>());
        reduce(votePrism, sumOp<label>());
        reduce(votePyr, sumOp<label>());
        reduce(voteTet, sumOp<label>());
        hexRef.inverse = (voteHex < 0);
        wedgeRef.inverse = (votePrism < 0);
        pyrRef.inverse = (votePyr < 0);
        tetRef.inverse = (voteTet < 0);

        Info<< "    cells: " << returnReduce(nStandard, sumOp<label>())
            << " standard (orientation votes hex " << voteHex
            << " prism " << votePrism << " pyr " << votePyr
            << " tet " << voteTet << "), "
            << returnReduce(nPoly, sumOp<label>()) << " polyhedral ("
            << returnReduce(nSubTets, sumOp<label>()) << " sub-tetrahedra, "
            << returnReduce(label(virtuals.size()), sumOp<label>())
            << " virtual centres, " << returnReduce(nNonPositive, sumOp<label>())
            << " non-positive sub-tetrahedra left out in "
            << returnReduce(nPolyNonPositive, sumOp<label>()) << " cells), "
            << returnReduce(nSkipped, sumOp<label>())
            << " without a free point, "
            << returnReduce(nCornerHex, sumOp<label>())
            << " hex cells with corner tetrahedra, "
            << returnReduce(nConcaveRef, sumOp<label>())
            << " concave cells with the " << concaveReference_
            << " reference" << endl;


        // ---- Boundary faces and feature edges with free points

        Boundary_wrapper bnd;
        Edge_wrapper crv;
        // Feature line of each feature point (labelMin: none, -1: several)
        labelList pointCurve(nPoints, labelMin);
        if (doBoundary)
        {
            for (const label patchi : smoothingPatches)
            {
                const polyPatch& pp = patches[patchi];
                if (pp.coupled() || isA<emptyPolyPatch>(pp))
                {
                    continue;
                }
                forAll(pp, i)
                {
                    const face& f = pp[i];
                    bool anyMoving = false;
                    for (const label pointi : f)
                    {
                        anyMoving = anyMoving || kind[pointi] > FREE;
                    }
                    if (anyMoving)
                    {
                        bnd.faces.emplace_back(f.begin(), f.end());
                        bnd.patch.push_back(unsigned(patchi));
                    }
                }
            }

            if (edgesPtr)
            {
                // Boundary edges, from the patches: mesh.nInternalEdges() is -1
                // when the mesh edges were built unordered (e.g. by hexRef8)
                edgeHashSet boundaryEdges;
                for (const polyPatch& pp : patches)
                {
                    if (pp.coupled() || isA<emptyPolyPatch>(pp))
                    {
                        continue;
                    }
                    const labelList& mp = pp.meshPoints();
                    for (const edge& le : pp.edges())
                    {
                        boundaryEdges.insert(edge(mp[le[0]], mp[le[1]]));
                    }
                }
                for (const edge& e : boundaryEdges.sortedToc())
                {
                    if
                    (
                        !onFeatureLine[e[0]] || !onFeatureLine[e[1]]
                     || (kind[e[0]] != FEATURE && kind[e[1]] != FEATURE)
                    )
                    {
                        continue;
                    }
                    // Not a chord between two feature lines
                    scalar cornerDist;
                    const scalar d = edgeMeshDist(e.centre(start), cornerDist);
                    if (d < featureTolerance_*e.mag(start))
                    {
                        crv.edges.push_back
                        (
                            {std::size_t(e[0]), std::size_t(e[1])}
                        );
                        // Its feature line: that of the nearest edge mesh edge
                        label c = -1;
                        if (edgeCurve.size())
                        {
                            const pointIndexHit hit =
                                edgeTreePtr().findNearest(e.centre(start), GREAT);
                            c = (hit.hit() ? edgeCurve[hit.index()] : -1);
                        }
                        crv.curve.push_back(unsigned(c + 1));
                        targetCombineOp()(pointCurve[e[0]], c);
                        targetCombineOp()(pointCurve[e[1]], c);
                    }
                }
            }
        }

        syncTools::syncPointList(mesh, pointCurve, targetCombineOp(), labelMin);
        if (setPointCurve)
        {
            featurePointCurve = pointCurve;
        }

        label nFrozen = 0, nSurface = 0, nFeature = 0;
        forAll(kind, pointi)
        {
            nFrozen += (kind[pointi] == FROZEN);
            nSurface += (kind[pointi] == SURFACE);
            nFeature += (kind[pointi] == FEATURE);
        }
        Info<< "    points: " << returnReduce(nFrozen, sumOp<label>())
            << " frozen, " << returnReduce(nSurface, sumOp<label>())
            << " on the surface, " << returnReduce(nFeature, sumOp<label>())
            << " on feature edges; "
            << returnReduce(label(bnd.faces.size()), sumOp<label>())
            << " boundary faces, "
            << returnReduce(label(crv.edges.size()), sumOp<label>())
            << " feature edges" << endl;


        // ---- Optimization
        // Serial: on this mesh. Parallel: the problem of all processors is
        // gathered on the master, with the points shared by processors merged
        // (globalMeshData::mergePoints), solved there once with its OpenMP
        // threads (as in serial: processor boundary points are smoothed too),
        // and the new point coordinates are broadcast.

        using VirtualList =
            std::vector<std::pair<std::size_t, poly_decomposition::Weights>>;

        auto runSmoother = [&]
        (
            std::vector<Vec>& XS,
            const Elements& elemsS,
            const Boundary_wrapper& bndS,
            const Edge_wrapper& crvS,
            const std::vector<std::size_t>& frozenS,
            const VirtualList& virtualsS,
            unsigned& nLbfgs
        ) -> bool
        {
            Mesh_wrapper meshW(XS, elemsS);
            Smoother smoother(meshW, bndS, crvS);

            {
                Smoother::Vertex_descriptor_map<std::array<bool, 3>> locks;
                for (const std::size_t v : frozenS)
                {
                    locks[v] = {true, true, true};
                }
                smoother.set_vertices_dim_locks(locks);
            }
            for (const auto& vv : virtualsS)
            {
                smoother.set_virtual_vertex(vv.first, vv.second);
            }

            // Queries per boundary face / feature edge: Mesh_smoothing_3 calls
            // them only for the faces/edges that moved enough since their last
            // query, from its OpenMP loops (the batch variants query all of
            // them, serially, at every L-BFGS iteration). Thread safe: the octree
            // nearest searches only read (trees, face normals and edge mesh
            // addressing built above).
            if (!bndS.faces.empty())
            {
                Smoother::Boundary_point_query query =
                    [&](Vec const& c, unsigned patchi, double) -> Smoother::Plane
                    {
                        // The regions of the face's patch, or the whole surface
                        const label t =
                        (
                            label(patchi) < patchTarget.size()
                          ? patchTarget[label(patchi)]
                          : -1
                        );
                        const triSurface& surf =
                            (t >= 0 ? *targetSurfs[t] : surfPtr());
                        const pointIndexHit hit = surfaceTree(t)
                            .findNearest(point(c[0], c[1], c[2]), GREAT);
                        if (!hit.hit())
                        {
                            return {c, Vec(0, 0, 1), 0.};
                        }
                        const vector& n = surf.faceNormals()[hit.index()];
                        return
                        {
                            Vec(hit.point().x(), hit.point().y(), hit.point().z()),
                            Vec(n.x(), n.y(), n.z()),
                            1.
                        };
                    };
                smoother.set_boundary_query(query);
                smoother.set_locked_boundary(false);
            }

            if (!crvS.edges.empty())
            {
                const edgeMesh& em = edgesPtr();
                Smoother::Curve_point_query query =
                    [&](Vec const& c, unsigned curveId, double) -> Smoother::Curve_tangent
                    {
                        // Its feature line (curve id - 1), or the whole edge mesh
                        const pointIndexHit hit = edgeNearest
                        (
                            point(c[0], c[1], c[2]),
                            label(curveId) - 1
                        );
                        if (!hit.hit())
                        {
                            return {c, Vec(1, 0, 0), 0.};
                        }
                        const vector t =
                            normalised(em.edges()[hit.index()].vec(em.points()));
                        return
                        {
                            Vec(hit.point().x(), hit.point().y(), hit.point().z()),
                            Vec(t.x(), t.y(), t.z()),
                            1.
                        };
                    };
                smoother.set_curves_query(query);
            }

            smoother.set_boundary_weight(boundaryWeight_);
            smoother.set_minimum_valid_edge_size
            (
                minValidEdgeLength_ > 0 ? minValidEdgeLength_ : 0.1*meshMinEdge
            );
            smoother.set_max_number_of_iteration(unsigned(max(maxIter_, label(1))));
            smoother.set_max_number_of_lbfgs_iteration
            (
                unsigned(max(maxLbfgsIter_, label(1)))
            );
            smoother.set_min_number_of_iteration(unsigned(max(minIter_, label(0))));
            smoother.set_lbfgs_tolerances(lbfgsDelta_, lbfgsGEpsilon_);
            smoother.set_optimization_mode
            (
                optimizationMode_ == "maxMinQuality"
              ? Mesh_smoothing_3::Parameters::MIN_MAXING_CONFORMAL
              : Mesh_smoothing_3::Parameters::CONFORMAL
            );
            smoother.set_verbose(verbose_);

            const bool ok = smoother.run();
            nLbfgs = smoother.get_total_number_of_lbfgs_iterations();
            return ok;
        };

        bool valid = true;
        unsigned nLbfgs = 0;

        if (!gather)
        {
            std::vector<std::size_t> frozen;
            forAll(kind, pointi)
            {
                if (kind[pointi] == FROZEN)
                {
                    frozen.push_back(std::size_t(pointi));
                }
            }
            valid = runSmoother(X, elems, bnd, crv, frozen, virtuals, nLbfgs);
        }
        else
        {
            labelList pointToGlobal;
            labelList uniquePoints;
            const label nGlobal =
                mesh.globalData().mergePoints(pointToGlobal, uniquePoints)
               ->totalSize();

            // Vertices sent with global numbers: a real point by its global
            // number, a virtual centre (local index nPoints + k) as -(k + 1)
            auto encode = [&](const std::size_t v) -> label
            {
                return
                (
                    v < std::size_t(nPoints)
                  ? pointToGlobal[label(v)]
                  : -label(v - std::size_t(nPoints)) - 1
                );
            };

            // This processor's part of the problem
            labelList vOff(label(virtuals.size()) + 1, Zero);
            DynamicList<label> vIdx;
            DynamicList<scalar> vW;
            forAll(virtuals, k)
            {
                for (const auto& nw : virtuals[k].second)
                {
                    vIdx.append(pointToGlobal[label(nw.first)]);
                    vW.append(nw.second);
                }
                vOff[k + 1] = vIdx.size();
            }

            // Cells: 0 polyhedral (sub-tetrahedra with references), 1 hex,
            // 2 prism, 3 pyramid, 4 tet
            DynamicList<label> cType;
            DynamicList<label> cOff(1, label(0));
            DynamicList<label> cNodes;
            DynamicList<scalar> cRef;
            forAll(elems.nodes, celli)
            {
                const Shape* s = elems.shape[celli];
                if (!s)
                {
                    continue;
                }
                const label t =
                (
                    s == &hexRef ? 1
                  : s == &wedgeRef ? 2
                  : s == &pyrRef ? 3
                  : s == &tetRef ? 4
                  : 0
                );
                cType.append(t);
                for (const std::size_t v : elems.nodes[celli])
                {
                    cNodes.append(encode(v));
                }
                cOff.append(cNodes.size());
                if (t == 0)
                {
                    for (const auto& r : polys[celli].ref)
                    {
                        for (const Vec& c : r)
                        {
                            cRef.append(c[0]);
                            cRef.append(c[1]);
                            cRef.append(c[2]);
                        }
                    }
                }
            }

            DynamicList<label> fOff(1, label(0));
            DynamicList<label> fNodes;
            labelList fPatch(label(bnd.faces.size()));
            forAll(fPatch, i)
            {
                for (const std::size_t v : bnd.faces[i])
                {
                    fNodes.append(encode(v));
                }
                fOff.append(fNodes.size());
                fPatch[i] = label(bnd.patch[i]);
            }

            // Feature edges: (vertex, vertex, curve id)
            labelList ePairs(3*label(crv.edges.size()));
            forAll(crv.edges, i)
            {
                ePairs[3*i] = encode(crv.edges[i][0]);
                ePairs[3*i + 1] = encode(crv.edges[i][1]);
                ePairs[3*i + 2] = label(crv.curve[i]);
            }

            if (Pstream::master())
            {
                std::vector<Vec> XG(std::size_t(nGlobal), Vec::Zero());
                labelList kindG(nGlobal, labelMax);
                Elements elemsG;
                std::deque<Poly_shape> polysG;      // (stable addresses)
                VirtualList virtualsG;
                Boundary_wrapper bndG;
                std::map<std::pair<std::size_t, std::size_t>, unsigned> edgeSet;

                auto append = [&]
                (
                    const labelList& p2g,
                    const pointField& pts,
                    const labelList& kindL,
                    const labelList& vOffL,
                    const labelList& vIdxL,
                    const scalarList& vWL,
                    const labelList& cTypeL,
                    const labelList& cOffL,
                    const labelList& cNodesL,
                    const scalarList& cRefL,
                    const labelList& fOffL,
                    const labelList& fNodesL,
                    const labelList& fPatchL,
                    const labelList& ePairsL
                )
                {
                    forAll(p2g, i)
                    {
                        const point& p = pts[i];
                        XG[std::size_t(p2g[i])] = Vec(p.x(), p.y(), p.z());
                        kindG[p2g[i]] = min(kindG[p2g[i]], kindL[i]);
                    }

                    // Virtual centres of this processor: appended
                    const std::size_t vBase = XG.size();
                    for (label k = 0; k + 1 < vOffL.size(); ++k)
                    {
                        poly_decomposition::Weights w;
                        Vec p = Vec::Zero();
                        for (label j = vOffL[k]; j < vOffL[k + 1]; ++j)
                        {
                            w.push_back({std::size_t(vIdxL[j]), vWL[j]});
                            p += vWL[j]*XG[std::size_t(vIdxL[j])];
                        }
                        virtualsG.push_back({XG.size(), std::move(w)});
                        XG.push_back(p);
                    }
                    auto decode = [vBase](const label l) -> std::size_t
                    {
                        return
                        (
                            l >= 0
                          ? std::size_t(l)
                          : vBase + std::size_t(-l - 1)
                        );
                    };

                    label refi = 0;
                    forAll(cTypeL, c)
                    {
                        std::vector<std::size_t> nodes;
                        nodes.reserve(std::size_t(cOffL[c + 1] - cOffL[c]));
                        for (label j = cOffL[c]; j < cOffL[c + 1]; ++j)
                        {
                            nodes.push_back(decode(cNodesL[j]));
                        }
                        const Shape* s = nullptr;
                        switch (cTypeL[c])
                        {
                            case 1: s = &hexRef; break;
                            case 2: s = &wedgeRef; break;
                            case 3: s = &pyrRef; break;
                            case 4: s = &tetRef; break;
                            default:
                            {
                                Poly_shape& ps = polysG.emplace_back();
                                ps.ref.resize(nodes.size()/4);
                                for (auto& r : ps.ref)
                                {
                                    for (Vec& v : r)
                                    {
                                        v = Vec
                                        (
                                            cRefL[refi],
                                            cRefL[refi + 1],
                                            cRefL[refi + 2]
                                        );
                                        refi += 3;
                                    }
                                }
                                s = &ps;
                            }
                        }
                        elemsG.nodes.push_back(std::move(nodes));
                        elemsG.shape.push_back(s);
                    }

                    forAll(fPatchL, i)
                    {
                        std::vector<std::size_t> f;
                        for (label j = fOffL[i]; j < fOffL[i + 1]; ++j)
                        {
                            f.push_back(decode(fNodesL[j]));
                        }
                        bndG.faces.push_back(std::move(f));
                        bndG.patch.push_back(unsigned(fPatchL[i]));
                    }

                    for (label i = 0; i + 2 < ePairsL.size(); i += 3)
                    {
                        const std::size_t a = decode(ePairsL[i]);
                        const std::size_t b = decode(ePairsL[i + 1]);
                        edgeSet.insert
                        (
                            {{std::min(a, b), std::max(a, b)}, unsigned(ePairsL[i + 2])}
                        );
                    }
                };

                append
                (
                    pointToGlobal, start, kind, vOff, vIdx, vW, cType, cOff,
                    cNodes, cRef, fOff, fNodes, fPatch, ePairs
                );
                for (const int proci : UPstream::subProcs())
                {
                    IPstream is(UPstream::commsTypes::scheduled, proci);
                    labelList p2gL, kindL, vOffL, vIdxL, cTypeL, cOffL, cNodesL;
                    labelList fOffL, fNodesL, fPatchL, ePairsL;
                    pointField pts;
                    scalarList vWL, cRefL;
                    is  >> p2gL >> pts >> kindL >> vOffL >> vIdxL >> vWL
                        >> cTypeL >> cOffL >> cNodesL >> cRefL
                        >> fOffL >> fNodesL >> fPatchL >> ePairsL;
                    append
                    (
                        p2gL, pts, kindL, vOffL, vIdxL, vWL, cTypeL, cOffL,
                        cNodesL, cRefL, fOffL, fNodesL, fPatchL, ePairsL
                    );
                }

                Edge_wrapper crvG;
                crvG.edges.reserve(edgeSet.size());
                for (const auto& e : edgeSet)
                {
                    crvG.edges.push_back({e.first.first, e.first.second});
                    crvG.curve.push_back(e.second);
                }
                std::vector<std::size_t> frozenG;
                forAll(kindG, g)
                {
                    if (kindG[g] == FROZEN)
                    {
                        frozenG.push_back(std::size_t(g));
                    }
                }

                Info<< "    gathered on the master: " << nGlobal << " points, "
                    << virtualsG.size() << " virtual centres, "
                    << elemsG.nodes.size() << " cells, " << bndG.faces.size()
                    << " boundary faces, " << crvG.edges.size()
                    << " feature edges, " << frozenG.size() << " frozen, "
                    << timer.timeIncrement() << " s" << endl;

                valid =
                    runSmoother(XG, elemsG, bndG, crvG, frozenG, virtualsG, nLbfgs);

                pointField newG(nGlobal);
                forAll(newG, g)
                {
                    const Vec& v = XG[std::size_t(g)];
                    newG[g] = point(v[0], v[1], v[2]);
                }
                // (point to point: the other ranks wait for it sleeping)
                for (const int proci : UPstream::subProcs())
                {
                    OPstream os(UPstream::commsTypes::scheduled, proci);
                    os  << newG << valid << label(nLbfgs);
                }
                forAll(pointToGlobal, pointi)
                {
                    const point& p = newG[pointToGlobal[pointi]];
                    X[pointi] = Vec(p.x(), p.y(), p.z());
                }
            }
            else
            {
                {
                    OPstream os
                    (
                        UPstream::commsTypes::scheduled,
                        UPstream::masterNo()
                    );
                    os  << pointToGlobal << start << kind << vOff
                        << labelList(vIdx) << scalarList(vW)
                        << labelList(cType) << labelList(cOff)
                        << labelList(cNodes) << scalarList(cRef)
                        << labelList(fOff) << labelList(fNodes) << fPatch
                        << ePairs;
                }
                // Wait for the master without holding a core (a blocking
                // receive polls: the master's threads would share the core)
                while
                (
                    UPstream::probeMessage
                    (
                        UPstream::commsTypes::nonBlocking,
                        UPstream::masterNo()
                    ).first < 0
                )
                {
                    std::this_thread::sleep_for(std::chrono::milliseconds(20));
                }
                pointField newG;
                label n = 0;
                {
                    IPstream is
                    (
                        UPstream::commsTypes::scheduled,
                        UPstream::masterNo()
                    );
                    is  >> newG >> valid >> n;
                }
                nLbfgs = unsigned(n);
                forAll(pointToGlobal, pointi)
                {
                    const point& p = newG[pointToGlobal[pointi]];
                    X[pointi] = Vec(p.x(), p.y(), p.z());
                }
            }
        }

        if (!gather)
        {
            reduce(valid, andOp<bool>());
        }
        Info<< "    Mesh_smoothing_3 " << (valid ? "valid" : "NOT valid")
            << " after " << nLbfgs << " L-BFGS iterations, "
            << timer.timeIncrement() << " s" << endl;
        if (!valid)
        {
            WarningInFunction
                << "Mesh_smoothing_3 ended with inverted sub-tetrahedra"
                << nl << endl;
        }

        // New positions; frozen points exactly as given (Mesh_smoothing_3
        // rescales the coordinates internally)
        pointField moved(start);
        forAll(moved, pointi)
        {
            if (kind[pointi] != FROZEN)
            {
                moved[pointi] = point(X[pointi][0], X[pointi][1], X[pointi][2]);
            }
        }
        return moved;
    };

    pointField moved;
    if (!Pstream::parRun())
    {
        setThreads(false);
        moved = smoothPass(start, kind, false, true);
    }
    else if (parallelMode_ == "gather")
    {
        setThreads(false);
        moved = smoothPass(start, kind, true, true);
    }
    else
    {
        // seams: 1. every processor smooths its own part, its processor
        // points frozen; 2. the cells within seamLayers layers of the
        // processor boundaries are smoothed again, gathered on the master
        boolList onCut(nPoints, false);
        for (const polyPatch& pp : patches)
        {
            if (isA<processorPolyPatch>(pp))
            {
                for (const label pointi : pp.meshPoints())
                {
                    onCut[pointi] = true;
                }
            }
        }

        labelList kindA(kind);
        forAll(kindA, pointi)
        {
            if (onCut[pointi])
            {
                kindA[pointi] = FROZEN;
            }
        }
        Info<< "    pass 1 (parallelMode seams): every processor its own"
            << " part, processor boundary points frozen" << endl;
        setThreads(true);
        const pointField movedA(smoothPass(start, kindA, false, true));

        const labelListList& cellPoints = mesh.cellPoints();
        boolList inBand(onCut);
        for (label layer = 0; layer < seamLayers_; ++layer)
        {
            boolList next(inBand);
            forAll(cellPoints, celli)
            {
                bool touches = false;
                for (const label pointi : cellPoints[celli])
                {
                    if (inBand[pointi])
                    {
                        touches = true;
                        break;
                    }
                }
                if (touches)
                {
                    for (const label pointi : cellPoints[celli])
                    {
                        next[pointi] = true;
                    }
                }
            }
            syncTools::syncPointList(mesh, next, orEqOp<bool>(), false);
            inBand.transfer(next);
        }

        labelList kindB(kind);
        label nBand = 0;
        forAll(kindB, pointi)
        {
            if (!inBand[pointi])
            {
                kindB[pointi] = FROZEN;
            }
            else if (kind[pointi] != FROZEN)
            {
                ++nBand;
            }
        }
        Info<< "    pass 2: " << returnReduce(nBand, sumOp<label>())
            << " points (counted per processor) within " << seamLayers_
            << " cell layers of the processor boundaries, gathered on the"
            << " master" << endl;
        setThreads(false);
        moved = smoothPass(movedA, kindB, true, false);
    }


    // ---- Result

    pointField newPoints(start);
    label nProjected = 0, nNotProjected = 0;
    // Projection only if it is a correction, not a jump (to another part of
    // the surface or another feature line): within half the local shortest
    // edge
    auto project = [&](point& p, const pointIndexHit& hit, const label pointi)
    {
        if (hit.hit() && mag(hit.point() - p) < 0.5*pointMinEdge[pointi])
        {
            p = hit.point();
            ++nProjected;
        }
        else
        {
            ++nNotProjected;
        }
    };
    forAll(newPoints, pointi)
    {
        if (kind[pointi] == FROZEN)
        {
            continue;               // exactly as before (no rescaling noise)
        }
        point p(moved[pointi]);

        if (projectBoundary_ && kind[pointi] == SURFACE)
        {
            project
            (
                p,
                surfaceTree(pointTarget[pointi]).findNearest(p, GREAT),
                pointi
            );
        }
        else if (projectBoundary_ && kind[pointi] == FEATURE)
        {
            project(p, edgeNearest(p, featurePointCurve[pointi]), pointi);
        }
        newPoints[pointi] = p;
    }

    // ---- Quality guard (as the rollback of salome-octree-mesher smoothers.py)
    // The energy keeps the face-centre sub-tetrahedra valid, not OpenFOAM's
    // face-decomposition tets (from a face point), and has no skewness or
    // twist term. The mesh is checked as snappyHexMesh's scaleMesh does
    // (motionSmoother::checkMesh with the meshQualityControls); the
    // displacement of the points of the cells of each face that is wrong
    // and was not before is halved (zero below 0.1), until none is left.
    // The checks use the mesh's own geometry (polyMeshGeometry's shared base
    // point test reads it): the mesh is moved, and left at the result as
    // newSmoothSolver does (snappy restores it).
    if (qualityGuard_)
    {
        const scalar guardStart = timer.elapsedTime();
        const dictionary qualityDict(meshQualityDict());
        const labelListList& pointCells = mesh.pointCells();
        const labelListList& cellPoints = mesh.cellPoints();
        const faceList& faces = mesh.faces();
        polyMesh& movingMesh = const_cast<polyMesh&>(mesh);
        // checkMesh applies the internal skewness limit to the boundary
        // faces too (snappy: maxBoundarySkewness, usually 20): a boundary
        // face above it and above its skewness before is wrong as well
        const scalar maxSkew = qualityDict.get<scalar>("maxInternalSkewness");
        scalarField skew0;
        auto wrong = [&](const pointField& p, labelHashSet& wrongFaces)
        {
            movingMesh.movePoints(p);
            motionSmoother::checkMesh(false, mesh, qualityDict, wrongFaces);
            // checkMesh's face tets (edge, face centre, cell centre): snappy
            // checks the tets from a face base point instead, so a face can
            // pass snappy and fail checkMesh
            if (guardFaceTets_)
            {
                polyMeshTetDecomposition::checkFaceTets
                (
                    mesh,
                    polyMeshTetDecomposition::minTetQuality,
                    false,
                    &wrongFaces
                );
                // checkFaceTets leaves out the neighbour tets of coupled faces
                // (centroidalSmoothing): check them as for an internal face
                {
                    const vectorField& cc = mesh.cellCentres();
                    const vectorField& fc = mesh.faceCentres();
                    const pointField& pts = mesh.points();
                    pointField neiCc;
                    syncTools::swapBoundaryCellPositions(mesh, cc, neiCc);
                    for (const polyPatch& pp : mesh.boundaryMesh())
                    {
                        if (!pp.coupled())
                        {
                            continue;
                        }
                        forAll(pp, i)
                        {
                            const label facei = pp.start() + i;
                            const face& f = mesh.faces()[facei];
                            forAll(f, fp)
                            {
                                if
                                (
                                    tetPointRef
                                    (
                                        pts[f[fp]],
                                        pts[f.nextLabel(fp)],
                                        fc[facei],
                                        neiCc[facei - mesh.nInternalFaces()]
                                    ).quality()
                                  < polyMeshTetDecomposition::minTetQuality
                                )
                                {
                                    wrongFaces.insert(facei);
                                    break;
                                }
                            }
                        }
                    }
                }
            }
            if (boundarySkewnessAsInternal_)
            {
                const scalarField skew
                (
                    primitiveMeshTools::faceSkewness
                    (
                        mesh, mesh.points(), mesh.faceCentres(),
                        mesh.faceAreas(), mesh.cellCentres()
                    )
                );
                if (skew0.empty())
                {
                    skew0 = skew;
                }
                for
                (
                    label facei = mesh.nInternalFaces();
                    facei < mesh.nFaces();
                    ++facei
                )
                {
                    if (skew[facei] > max(maxSkew, skew0[facei]))
                    {
                        wrongFaces.insert(facei);
                    }
                }
            }
        };

        labelHashSet wrong0;
        wrong(start, wrong0);

        const vectorField delta(newPoints - start);
        scalarField scale(nPoints, 1.0);
        // Stops when the count has not gone down for 5 rounds: the faces
        // left are for snappy's scaleMesh (whose scaling is smoothed)
        // The result is the round with the fewest new faces in error (on an
        // invalid input, e.g. a cut-cell mesh, halving can make it worse)
        label nIter = 0, nBad = 0, nBest = labelMax, bestIter = 0;
        scalarField bestScale(scale);
        for (; nIter < 30; ++nIter)
        {
            labelHashSet wrongNow;
            wrong(start + scale*delta, wrongNow);

            bitSet badFace(mesh.nFaces());
            for (const label facei : wrongNow)
            {
                if (!wrong0.found(facei))
                {
                    badFace.set(facei);
                }
            }
            nBad = returnReduce(label(badFace.count()), sumOp<label>());
            Info<< "    quality guard round " << nIter << ": "
                << returnReduce(wrongNow.size(), sumOp<label>())
                << " faces in error (" << returnReduce(wrong0.size(), sumOp<label>())
                << " before), " << nBad << " new" << endl;
            if (nBad < nBest)
            {
                nBest = nBad;
                bestIter = nIter;
                bestScale = scale;
            }
            if (nBad == 0 || nIter - bestIter >= 5)
            {
                break;
            }

            // The points of all cells around the points of the face: a
            // reduction on the face's cells only makes a kink next to them,
            // and the error moves on by one cell per round
            boolList reduceMove(nPoints, false);
            for (const label facei : badFace)
            {
                for (const label fp : faces[facei])
                {
                    for (const label celli : pointCells[fp])
                    {
                        for (const label pointi : cellPoints[celli])
                        {
                            reduceMove[pointi] = true;
                        }
                    }
                }
            }
            syncTools::syncPointList(mesh, reduceMove, orEqOp<bool>(), false);
            forAll(scale, pointi)
            {
                if (reduceMove[pointi])
                {
                    scale[pointi] =
                        (scale[pointi] > 0.1 ? 0.5*scale[pointi] : 0);
                }
            }
        }
        label nReduced = 0;
        forAll(bestScale, pointi)
        {
            nReduced += (bestScale[pointi] < 1);
            newPoints[pointi] = start[pointi] + bestScale[pointi]*delta[pointi];
        }
        movingMesh.movePoints(newPoints);
        Info<< "    quality guard: best round " << bestIter
            << ", displacement reduced at "
            << returnReduce(nReduced, sumOp<label>()) << " points, "
            << nBest << " new faces in error left, "
            << timer.elapsedTime() - guardStart << " s" << endl;
    }

    vectorField& disp = pointDisplacement_.primitiveFieldRef();
    const pointField& p0 = points0();
    scalar maxRel = 0, sumRel = 0;
    label nMoved = 0;
    forAll(disp, pointi)
    {
        disp[pointi] = newPoints[pointi] - p0[pointi];
        const scalar rel = mag(newPoints[pointi] - start[pointi])/pointMinEdge[pointi];
        if (kind[pointi] != FROZEN)
        {
            maxRel = max(maxRel, rel);
            sumRel += rel;
            ++nMoved;
        }
    }
    reduce(maxRel, maxOp<scalar>());
    sumRel = returnReduce(sumRel, sumOp<scalar>());
    nMoved = returnReduce(nMoved, sumOp<label>());

    Info<< "    projected " << returnReduce(nProjected, sumOp<label>())
        << " boundary points (" << returnReduce(nNotProjected, sumOp<label>())
        << " too far from their target: not projected); displacement / local min edge: mean "
        << (nMoved ? sumRel/nMoved : 0) << " max " << maxRel << nl
        << "    total " << timer.elapsedTime() << " s" << nl << endl;
}


Foam::tmp<Foam::pointField>
Foam::meshOptimizationMotionSolver::curPoints() const
{
    return points0() + pointDisplacement_.primitiveField();
}


// ************************************************************************* //
