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
#include "motionSmoother.H"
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

    std::size_t nb_edges() const { return edges.size(); }
    Range edge_range() const { return Range{0, edges.size()}; }
    unsigned curve_id(std::size_t) const { return 0; }
    std::size_t edge_vertex(std::size_t e, unsigned i) const
    {
        return edges[e][i];
    }
};

using Smoother =
    Mesh_smoothing_3::Mesh_smoother<Mesh_wrapper, Boundary_wrapper, Edge_wrapper>;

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
    boundarySkewnessAsInternal_ =
        dict.getOrDefault<bool>("boundarySkewnessAsInternal", true);

    Info<< typeName << " coefficients:" << nl
        << "    maxIter = " << maxIter_ << nl
        << "    maxLbfgsIter = " << maxLbfgsIter_ << nl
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
        << "    boundarySkewnessAsInternal = " << boundarySkewnessAsInternal_
        << nl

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

    #ifdef _OPENMP
    {
        label nThreads = nThreads_;
        if (nThreads <= 0 && Pstream::parRun())
        {
            nThreads = 1;
        }
        if (nThreads > 0)
        {
            omp_set_num_threads(nThreads);
        }
        Info<< "    OpenMP threads: " << omp_get_max_threads() << endl;
    }
    #endif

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
            const bool smooth =
                !pp.coupled()
             && !isA<emptyPolyPatch>(pp)
             && smoothingPatches.found(patchi);
            for (const label pointi : pp.meshPoints())
            {
                (smooth ? onSmoothing : onOther)[pointi] = true;
            }
        }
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
                    surfSearchPtr().tree().findNearest(start[pointi], GREAT);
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

    // Coupled points: the most constrained kind wins (FROZEN < FREE <
    // SURFACE < FEATURE only matters for FROZEN: processor points are
    // frozen anyway)
    syncTools::syncPointList(mesh, kind, minEqOp<label>(), label(FREE));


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
            poly_decomposition::polyhedron(cellFaces, P, popt);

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
        if (!ps.ref.empty())
        {
            elems.shape[celli] = &ps;
        }
    }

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
        << " without a free point" << endl;


    // ---- Boundary faces and feature edges with free points

    Boundary_wrapper bnd;
    Edge_wrapper crv;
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
                }
            }
        }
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

    Mesh_wrapper meshW(X, elems);
    Smoother smoother(meshW, bnd, crv);

    {
        Smoother::Vertex_descriptor_map<std::array<bool, 3>> locks;
        forAll(kind, pointi)
        {
            if (kind[pointi] == FROZEN)
            {
                locks[std::size_t(pointi)] = {true, true, true};
            }
        }
        smoother.set_vertices_dim_locks(locks);
    }
    for (const auto& vv : virtuals)
    {
        smoother.set_virtual_vertex(vv.first, vv.second);
    }

    // Queries per boundary face / feature edge: Mesh_smoothing_3 calls them
    // only for the faces/edges that moved enough since their last query,
    // from its OpenMP loops (the batch variants query all of them, serially,
    // at every L-BFGS iteration). Thread safe: the octree nearest searches
    // only read (trees, face normals and edge mesh addressing built above).
    if (!bnd.faces.empty())
    {
        const triSurface& surf = surfPtr();
        const indexedOctree<treeDataTriSurface>& surfTree =
            surfSearchPtr().tree();
        Smoother::Boundary_point_query query =
            [&surf, &surfTree](Vec const& c, unsigned, double) -> Smoother::Plane
            {
                const pointIndexHit hit =
                    surfTree.findNearest(point(c[0], c[1], c[2]), GREAT);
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

    if (!crv.edges.empty())
    {
        const edgeMesh& em = edgesPtr();
        const indexedOctree<treeDataEdge>& edgeTree = edgeTreePtr();
        Smoother::Curve_point_query query =
            [&em, &edgeTree](Vec const& c, unsigned, double) -> Smoother::Curve_tangent
            {
                const pointIndexHit hit =
                    edgeTree.findNearest(point(c[0], c[1], c[2]), GREAT);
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
    smoother.set_optimization_mode
    (
        optimizationMode_ == "maxMinQuality"
      ? Mesh_smoothing_3::Parameters::MIN_MAXING_CONFORMAL
      : Mesh_smoothing_3::Parameters::CONFORMAL
    );
    smoother.set_verbose(verbose_ && Pstream::master());

    const bool valid = smoother.run();

    Info<< "    Mesh_smoothing_3 " << (valid ? "valid" : "NOT valid")
        << " after " << smoother.get_total_number_of_lbfgs_iterations()
        << " L-BFGS iterations (master), " << timer.timeIncrement() << " s"
        << endl;
    if (!returnReduce(valid, andOp<bool>()))
    {
        WarningInFunction
            << "Mesh_smoothing_3 ended with inverted sub-tetrahedra"
            << " (on at least one processor)" << nl << endl;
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
        point p(X[pointi][0], X[pointi][1], X[pointi][2]);

        if (projectBoundary_ && kind[pointi] == SURFACE)
        {
            project(p, surfSearchPtr().tree().findNearest(p, GREAT), pointi);
        }
        else if (projectBoundary_ && kind[pointi] == FEATURE)
        {
            project(p, edgeTreePtr().findNearest(p, GREAT), pointi);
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
        label nIter = 0, nBad = 0, nBest = labelMax, bestIter = 0;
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
        forAll(scale, pointi)
        {
            nReduced += (scale[pointi] < 1);
            newPoints[pointi] = start[pointi] + scale[pointi]*delta[pointi];
        }
        movingMesh.movePoints(newPoints);
        Info<< "    quality guard: displacement reduced at "
            << returnReduce(nReduced, sumOp<label>()) << " points, "
            << nBad << " new faces in error left, "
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
