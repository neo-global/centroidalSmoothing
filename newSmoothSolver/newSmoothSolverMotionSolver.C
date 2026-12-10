#include "newSmoothSolverMotionSolver.H"

#include "addToRunTimeSelectionTable.H"
#include "PstreamReduceOps.H"
#include "IOobject.H"
#include "dimensionedScalar.H"
#include "mathematicalConstants.H"

// The smoothing core: upstream smoothMesh src/smoothMesh.C, copied verbatim
// into smoothMesh/ (it includes boundaryPointSmoothing.C and
// orthogonalBoundaryBlending.C). Its free functions are used by solve()
// below; its main() is compiled under another name and never called.
#define main smoothMeshStandaloneMain
#include "smoothMesh.C"
#undef main


namespace Foam
{

defineTypeNameAndDebug(newSmoothSolverMotionSolver, 0);

addToRunTimeSelectionTable
(
    displacementMotionSolver,
    newSmoothSolverMotionSolver,
    dictionary 
);


addToRunTimeSelectionTable
(
    displacementMotionSolver,
    newSmoothSolverMotionSolver,
    displacement 
);

// * * * * * * * * Constructors * * * * * * * * //

newSmoothSolverMotionSolver::newSmoothSolverMotionSolver
(
    const polyMesh& mesh,
    const IOdictionary& dict
)
:
    displacementMotionSolver(mesh, dict, typeName),

    intValue_(0),
    initEdgesFileName_("constant/geometry/initEdges.obj"),
    targetEdgesFileName_("constant/geometry/targetEdges.obj"),
    targetSurfacesFileName_("constant/geometry/targetSurfaces.obj"),
    userScalar_(0),
    userWord_("none"),
    stringList_(),

    minEdgeLength_(0),
    maxStepLength_(0),
    relStepFrac_(0.5),
    totalMinFreeze_(false),

    minAngle_(35),
    maxAngle_(160),

    edgeAngleConstraint_(true),
    faceAngleConstraint_(true),

    layerMaxBlendingFraction_(0.3),
    layerEdgeLength_(0),
    layerExpansionRatio_(1.3),

    minLayers_(1),
    maxLayers_(4),

    internalSmoothingBlendingFraction_(0),
    relTol_(0.02),

    centroidalIters_(1000),
    writeInterval_(1000),

    distanceTolerance_(0),

    boundarySmoothing_(true),
    useSnappyFeatures_(true)
{
    readCoeffs(mesh, coeffDict());
}


newSmoothSolverMotionSolver::newSmoothSolverMotionSolver
(
    const polyMesh& mesh,
    const IOdictionary& dict,
    const pointVectorField& pointDisplacement,
    const pointIOField& points0
)
:
    displacementMotionSolver
    (
        mesh,
        dict,
        pointDisplacement,
        points0,
        typeName
    ),

    intValue_(0),
    initEdgesFileName_("constant/geometry/initEdges.obj"),
    targetEdgesFileName_("constant/geometry/targetEdges.obj"),
    targetSurfacesFileName_("constant/geometry/targetSurfaces.obj"),
    userScalar_(0),
    userWord_("none"),
    stringList_(),

    minEdgeLength_(0),
    maxStepLength_(0),
    relStepFrac_(0.5),
    totalMinFreeze_(false),

    minAngle_(35),
    maxAngle_(160),

    edgeAngleConstraint_(true),
    faceAngleConstraint_(true),

    layerMaxBlendingFraction_(0.3),
    layerEdgeLength_(0),
    layerExpansionRatio_(1.3),

    minLayers_(1),
    maxLayers_(4),

    internalSmoothingBlendingFraction_(0),
    relTol_(0.02),

    centroidalIters_(1000),
    writeInterval_(1000),

    distanceTolerance_(0),

    boundarySmoothing_(true),
    useSnappyFeatures_(true)
{
    readCoeffs(mesh, coeffDict());
}


// * * * * * * * * Private functions * * * * * * * * //

scalar newSmoothSolverMotionSolver::meshMinEdgeLength
(
    const polyMesh& mesh
)
{
    const pointField& pts = mesh.points();
    const edgeList& edges = mesh.edges();

    scalar localMin = GREAT;

    forAll(edges, edgei)
    {
        const edge& e = edges[edgei];

        const scalar edgeLength =
            mag(pts[e[1]] - pts[e[0]]);

        localMin = min(localMin, edgeLength);
    }

    // Global minimum in parallel
    reduce(localMin, minOp<scalar>());

    if (localMin == GREAT)
    {
        FatalErrorInFunction
            << "Unable to calculate the minimum mesh edge length."
            << exit(FatalError);
    }

    return localMin;
}


void newSmoothSolverMotionSolver::readCoeffs
(
    const polyMesh& mesh,
    const dictionary& dict
)
{
    const scalar meshMin = meshMinEdgeLength(mesh);

    // User-defined data members
    intValue_ = dict.lookupOrDefault<label>("intValue", 0);

    initEdgesFileName_ =
        dict.lookupOrDefault<fileName>
        (
            "initEdgesFile",
            "constant/geometry/initEdges.obj" 		//-RM: initEdges.obj
        );

    targetEdgesFileName_ =
        dict.lookupOrDefault<fileName>
        (
            "targetEdgesFile",
            "constant/geometry/targetEdges.obj" 	//-RM: targetEdges.obj
        );

    targetSurfacesFileName_ =
        dict.lookupOrDefault<fileName>
        (
            "targetSurfacesFile",
            "constant/geometry/targetSurfaces.obj" 	//-RM: targetSurfaces.obj
        );

    userScalar_ =
        dict.lookupOrDefault<scalar>("userScalar", 0);

    userWord_ =
        dict.lookupOrDefault<word>("userWord", "none");

    stringList_ =
        dict.lookupOrDefault<List<string>>
        (
            "stringList",
            List<string>()
        );


    // Smoothing parameters
    minEdgeLength_ =
        dict.lookupOrDefault<scalar>
        (
            "minEdgeLength",
            0.5*meshMin
        );

    maxStepLength_ =
        dict.lookupOrDefault<scalar>
        (
            "maxStepLength",
            0.3*minEdgeLength_
        );

    // Defaults of minEdgeLength, maxStepLength, relStepFrac and relTol are
    // the adapter's pre-port values, not upstream 7d0fba7 ones
    // (0.2*meshMin, VGREAT, 0.3, 0.01): inside snappy the smoother runs on
    // the castellated mesh, where the upstream defaults produced negative
    // face-decomposition tets (see SYNC.md). Set the entries to get them.
    if (maxStepLength_ > 0.5*minEdgeLength_)
    {
        WarningInFunction
            << "The maximum allowed step length is more than "
            << "half of the minimum edge length. This may cause "
            << "instability in smoothing."
            << nl << endl;
    }

    relStepFrac_ =
        dict.lookupOrDefault<scalar>("relStepFrac", 0.5);

    totalMinFreeze_ =
        dict.lookupOrDefault<bool>("totalMinFreeze", false);

    minAngle_ =
        dict.lookupOrDefault<scalar>("minAngle", 35.0);

    maxAngle_ =
        dict.lookupOrDefault<scalar>("maxAngle", 160.0);

    edgeAngleConstraint_ =
        dict.lookupOrDefault<bool>("edgeAngleConstraint", true);

    faceAngleConstraint_ =
        dict.lookupOrDefault<bool>("faceAngleConstraint", true);

    boundarySmoothing_ =
        dict.lookupOrDefault<bool>("boundarySmoothing", true);

    useSnappyFeatures_ =
        dict.lookupOrDefault<bool>("useSnappyFeatures", true);

    // Threads per process for the smoothing core (centroidalSmoothing
    // only; results do not depend on it)
    smoothMeshThreads::nThreads() =
        max(1, dict.lookupOrDefault<label>("nThreads", 1));

    layerMaxBlendingFraction_ =
        dict.lookupOrDefault<scalar>
        (
            "layerMaxBlendingFraction",
            0.3
        );

    layerEdgeLength_ =
        dict.lookupOrDefault<scalar>
        (
            "layerEdgeLength",
            minEdgeLength_
        );

    layerExpansionRatio_ =
        dict.lookupOrDefault<scalar>
        (
            "layerExpansionRatio",
            1.3
        );

    minLayers_ =
        dict.lookupOrDefault<label>("minLayers", 1);

    maxLayers_ =
        dict.lookupOrDefault<label>("maxLayers", 4);

    internalSmoothingBlendingFraction_ =
        dict.lookupOrDefault<scalar>
        (
            "internalSmoothingBlendingFraction",
            0.0
        );

    relTol_ =
        dict.lookupOrDefault<scalar>("relTol", 0.02);

    centroidalIters_ =
        dict.lookupOrDefault<label>("centroidalIters", 1000);

    writeInterval_ =
        dict.lookupOrDefault<label>
        (
            "writeInterval",
            centroidalIters_
        );

    distanceTolerance_ =
        REL_TOL*min(meshMin, layerEdgeLength_);

    // Use the intended relative tolerance, if REL_TOL is defined
    // in your project, instead of the mathematical small constant.
    Info<< typeName << " coefficients:" << nl
        << "    meshMinEdgeLength = " << meshMin << nl
        << "    minEdgeLength = " << minEdgeLength_ << nl
        << "    maxStepLength = " << maxStepLength_ << nl
        << "    relStepFrac = " << relStepFrac_ << nl
        << "    totalMinFreeze = " << totalMinFreeze_ << nl
        << "    minAngle = " << minAngle_ << nl
        << "    maxAngle = " << maxAngle_ << nl
        << "    edgeAngleConstraint = " << edgeAngleConstraint_ << nl
        << "    faceAngleConstraint = " << faceAngleConstraint_ << nl
        << "    nThreads = " << smoothMeshThreads::nThreads() << nl
        << "    boundarySmoothing = " << boundarySmoothing_ << nl
        << "    useSnappyFeatures = " << useSnappyFeatures_ << nl
        << "    layerEdgeLength = " << layerEdgeLength_ << nl
        << "    minLayers = " << minLayers_ << nl
        << "    maxLayers = " << maxLayers_ << nl
        << "    relTol = " << relTol_ << nl
        << "    centroidalIters = " << centroidalIters_ << nl
        << "    writeInterval = " << writeInterval_ << nl
        << "    distanceTolerance = " << distanceTolerance_
        << endl;
}


// * * * * * * * * Member functions * * * * * * * * //

// solve() mirrors main() of upstream smoothMesh.C (see SYNC.md). Differences
// to upstream main(): options come from <solver>Coeffs (readCoeffs) instead of
// the command line, nothing is written to disk (snappyHexMesh writes the mesh;
// debug fields only with DebugSwitches newSmoothSolver 1), and the final
// coordinates are returned as pointDisplacement for curPoints().

void newSmoothSolverMotionSolver::solve()
{
    movePoints(curPoints());
    //-FO
    fvMesh& fvM = const_cast<fvMesh&>(refCast<const fvMesh>(this->mesh()));
    const fvMesh& mesh = fvM;
    //-FO

    // Storage for shortest edge length for points
    scalarList minEdgeLengths(mesh.nPoints(), Zero);

    double meshMinEdgeLength = 0, meshMaxEdgeLength = 0, meshPerimeter = 0;
    getMeshStats(mesh, minEdgeLengths, meshMinEdgeLength, meshMaxEdgeLength, meshPerimeter);

    const labelList layerPatchIds = patchIdsFromDict(mesh, coeffDict(), "layerPatches", false);
    const labelList smoothingPatchIds = patchIdsFromDict(mesh, coeffDict(), "smoothingPatches", true);

    // Relative file names (after $VAR / <case> expansion) are relative to
    // the case root, not to the working directory of the process (issue
    // #6). globalPath(): in parallel the files stay in the undecomposed
    // case.
    auto caseFile = [&mesh](const fileName& name)
    {
        fileName f(name);
        f.expand();
        return (f.isAbsolute() ? f : mesh.time().globalPath()/f);
    };
    const fileName initEdgesFileName(caseFile(initEdgesFileName_));
    const fileName targetEdgesFileName(caseFile(targetEdgesFileName_));
    const fileName targetSurfacesFileName(caseFile(targetSurfacesFileName_));

    const string initEdgesFileString(initEdgesFileName.c_str());
    const string targetEdgesFileString(targetEdgesFileName.c_str());
    const string targetSurfacesFileString(targetSurfacesFileName.c_str());

    // Storage for markers for internal points
    boolList isInternalPoint(mesh.nPoints(), false);
    const label nInternalPoints = findInternalMeshPoints(mesh, isInternalPoint);

    // Storage for number of edge hops to reach layer and free
    // boundaries for mesh points (for boundary layer treatment)
    labelList pointHopsToLayerBoundary(mesh.nPoints(), UNDEF_LABEL);
    labelList pointHopsToSmoothingBoundary(mesh.nPoints(), UNDEF_LABEL);

    // Storage for point normals (for boundary layer treatment)
    tmp<pointField> tPointNormals(new pointField(mesh.nPoints(), Zero));
    pointField& pointNormals = tPointNormals.ref();

    // Storage for neighbour point locations (for boundary layer treatment)
    tmp<pointField> tInnerNeighCoords(new pointField(mesh.nPoints(), UNDEF_VECTOR));
    pointField& innerNeighCoords = tInnerNeighCoords.ref();
    tmp<pointField> tOuterNeighCoords(new pointField(mesh.nPoints(), UNDEF_VECTOR));
    pointField& outerNeighCoords = tOuterNeighCoords.ref();

    // Storage for marking neighbour point being inside same processor
    // domain (for boundary layer treatment)
    boolList isInnerNeighInProc(mesh.nPoints(), false);
    boolList isOuterNeighInProc(mesh.nPoints(), false);

    // Storage for index map from point to neighbour point inside same
    // processor domain. One map points towards inner mesh, and
    // another map towards outer boundary. (for boundary layer treatment)
    labelList pointToInnerPointMap(mesh.nPoints(), UNDEF_LABEL);
    labelList pointToOuterPointMap(mesh.nPoints(), UNDEF_LABEL);

    // Boolean list for marking frozen points (points not allowed to
    // move during smoothing). This list is synced among processors.
    boolList isFrozenPoint(mesh.nPoints(), false);

    // Storage of different reasons for point freezing
    boolList isTooShortEdgePoint(mesh.nPoints(), false);
    boolList isTooSmallEdgeAnglePoint(mesh.nPoints(), false);
    boolList isTooLargeEdgeAnglePoint(mesh.nPoints(), false);
    boolList isTooSmallFaceAnglePoint(mesh.nPoints(), false);
    boolList isTooLargeFaceAnglePoint(mesh.nPoints(), false);

    // A list of point label lists to indicate cell sharing. Used in
    // aspectRatioSmoothing.
    Info << "Starting to build pointNeighPoints (this may take some time)" << endl;
    labelListList pointNeighPoints(mesh.nPoints());
    generatePointNeighPoints(mesh, pointNeighPoints);
    Info << "Done building pointNeighPoints" << endl << endl;

    // Lists of all cell faces (includes both internal and boundary
    // faces) for all cells
    labelListList cellFaces(mesh.nCells());
    generateCellFaces(mesh, cellFaces);

    // Target edge mesh edge indices for feature edge points
    labelList closestEdgeIs;
    labelList closestNeighborEdgeIs;

    // Check prerequisites for carrying out boundary layer treatment
    bool doLayerTreatment = false;
    if ((layerPatchIds.size() > 0) and (layerMaxBlendingFraction_ > SMALL))
    {
        doLayerTreatment = true;
        Info << "Enabled boundary layer treatment" << endl << endl;
    }
    else
    {
        Info << "Boundary layer treatment is disabled. Either no layerPatches were specified or boundaryMaxBlendingFraction is zero" << endl << endl;
    }

    // Point fields for reading isCornerPoint and isFeatureEdgePoint
    // classification saved by an earlier run (never written here)
    pointScalarField isCornerPointIO
    (
        IOobject
        (
            "isCornerPoint",
            fvM.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE,
            true
        ),
        pointMesh::New(mesh),
        dimensionedScalar(dimless, 0)
    );

    pointScalarField isFeatureEdgePointIO
    (
        IOobject
        (
            "isFeatureEdgePoint",
            fvM.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE,
            true
        ),
        pointMesh::New(mesh),
        dimensionedScalar(dimless, 0)
    );

    // Classification from snappyHexMesh (centroidalSmoothing): the points
    // snappy attracted to feature edges (constraint 2) and feature points
    // (constraint 3) in its last morph iteration. They go through the same
    // path as classification read from files; the edge meshes are then only
    // used as projection targets.
    bool snappyFeatures = false;
    // Points of patches snappy does not snap (snappyFeatureConstraint -1)
    boolList notSnappedPoint(mesh.nPoints(), false);
    if (boundarySmoothing_ && useSnappyFeatures_)
    {
        const pointScalarField* fcPtr =
            mesh.findObject<pointScalarField>("snappyFeatureConstraint");

        if (fcPtr)
        {
            snappyFeatures = true;
            const scalarField& fc = fcPtr->primitiveField();
            forAll(fc, pointI)
            {
                notSnappedPoint[pointI] = (fc[pointI] < -0.5);
                const label n = label(fc[pointI] + 0.5);
                isCornerPointIO.primitiveFieldRef()[pointI] = (n == 3);
                isFeatureEdgePointIO.primitiveFieldRef()[pointI] = (n == 2);
            }
            Info << "Feature edge and corner points from snappyHexMesh"
                 << " feature snapping (snappyFeatureConstraint)" << endl;
        }
    }

    // Determine do the pointScalarFields contain classification data
    bool foundClassificationDataInFiles = false;
    const label nCorners = gMax(isCornerPointIO);
    const label nFeatureEdges = gMax(isFeatureEdgePointIO);

    if ((nCorners > 0) or (nFeatureEdges > 0))
    {
        foundClassificationDataInFiles = true;
        Info << "Found corners and feature edges in isCornerPoint and isFeatureEdgePoint files" << endl << endl;
    }
    else
    {
        Info << "Did not find corners and feature edges in isCornerPoint and isFeatureEdgePoint files" << endl << endl;
    }

    // Check prerequisites for carrying out boundary point smoothing
    bool doBoundarySmoothing = false;
    if (! boundarySmoothing_)
    {
        Info << "Boundary point smoothing is disabled (boundarySmoothing false):"
             << " boundary points are frozen" << endl << endl;
    }
    else if ((fileExists(targetSurfacesFileString)) and
        ((fileExists(initEdgesFileString)) or (foundClassificationDataInFiles)) and
        (smoothingPatchIds.size() > 0))
    {
        doBoundarySmoothing = true;
        Info << "Enabled boundary point smoothing" << endl << endl;
    }
    else if (smoothingPatchIds.size() > 0)
    {
        WarningInFunction
            << "Boundary point smoothing is disabled: missing one or both of files:" << nl
            << "    " << targetSurfacesFileString << nl
            << "    " << initEdgesFileString << nl << endl;
    }
    else
    {
        Info << "Boundary point smoothing is disabled. Missing smoothingPatches, or one or both of files:" << endl
             << targetSurfacesFileString << endl
             << initEdgesFileString << endl << endl;
    }

    if ((doLayerTreatment) and (! doBoundarySmoothing))
    {
        Info << "WARNING: Boundary layer treatment will be done without boundary point smoothing. This can result in distorted boundary cells." << endl << endl;
    }

    // Objects for boundary point snapping to surfaces
    autoPtr<triSurface> surf(nullptr);
    autoPtr<triSurfaceSearch> searchSurfaces(nullptr);
    autoPtr<indexedOctree<treeDataTriSurface>> tree(nullptr);

    // Objects for boundary point snapping to feature edges
    autoPtr<edgeMesh> initEdges(nullptr);
    autoPtr<edgeMesh> targetEdges(nullptr);

    // Point classification lists
    boolList isConnectedToInternalPoint(mesh.nPoints(), false);
    boolList isFeatureEdgePoint(mesh.nPoints(), false);
    boolList isLayerSurfacePoint(mesh.nPoints(), false);
    boolList isSmoothingSurfacePoint(mesh.nPoints(), false);
    boolList isFrozenSurfacePoint(mesh.nPoints(), false);
    boolList isProcessorPoint(mesh.nPoints(), false);
    boolList isCornerPoint(mesh.nPoints(), false);
    boolList isSharpEdgePoint(mesh.nPoints(), false);

    // Storage for target corner point coordinates
    vectorList cornerPoints(mesh.nPoints(), UNDEF_VECTOR);

    // Storage for saving unique edge string indices of feature edges
    // for edges
    labelList targetEdgeStrings;

    // Storage for saving unique edge string indices of feature edges
    // for points
    labelList pointStrings(mesh.nPoints(), UNDEF_LABEL);

    // Preparations for boundary point smoothing
    if (doBoundarySmoothing)
    {
        // Target surface mesh, build search tree
        surf.reset(new triSurface(targetSurfacesFileName));
        Info << "Target surfaces file " << targetSurfacesFileName << " stats:" << endl;
        surf().writeStats(Info);
        Info << endl;

        searchSurfaces.reset(new triSurfaceSearch(surf));
        tree.reset(new indexedOctree<treeDataTriSurface>(searchSurfaces().tree()));

        // Initial and target feature edge meshes
        initEdges.reset(new edgeMesh(initEdgesFileName));
        Info << "Initial feature edges file " << initEdgesFileName << " stats:" << endl;
        initEdges().writeStats(Info);
        Info << endl;

        if (fileExists(targetEdgesFileString))
        {
            targetEdges.reset(new edgeMesh(targetEdgesFileName));
            Info << "Target feature edges file " << targetEdgesFileName << " stats:" << endl;
            targetEdges().writeStats(Info);
        }
        else
        {
            targetEdges.reset(new edgeMesh(initEdgesFileName));
            Info << "WARNING: Initial feature edges will be used also as target edges, because" << endl
                 << "did not find file " << targetEdgesFileString << "." << endl << endl;
        }

        // Check sanity of edge meshes
        Info << "Checking initial edge mesh sanity" << endl;
        checkEdgeMeshSanity(initEdges, meshMinEdgeLength, meshPerimeter, 0.5);
        Info << "Checking target edge mesh sanity" << endl;
        checkEdgeMeshSanity(targetEdges, meshMinEdgeLength, meshPerimeter, 10.0);

        // Generate indices for target edge mesh edge strings
        Info << endl << "Starting to build targetEdgeStrings (this may take a while)" << endl;
        findEdgeMeshStrings(targetEdgeStrings, targetEdges);
        Info << endl;

        // A point snappy snapped to a feature point is a corner only if the
        // target edge mesh has a corner (a point without exactly two edges)
        // there; otherwise (e.g. a kink inside an edge string) it is kept as
        // a feature edge point. Corners take the closest edge mesh corner as
        // their target, which may be far away.
        if (snappyFeatures)
        {
            const edgeMesh& em = targetEdges();
            boolList noCorner(mesh.nPoints(), false);
            forAll(mesh.points(), pointI)
            {
                if (isCornerPointIO[pointI] < 0.5) continue;

                const point& pt = mesh.points()[pointI];
                scalar d = GREAT;
                forAll(em.points(), emPointI)
                {
                    if (em.pointEdges()[emPointI].size() != 2)
                    {
                        d = min(d, mag(pt - em.points()[emPointI]));
                    }
                }
                noCorner[pointI] = (d > 0.5*minEdgeLengths[pointI]);
            }
            syncPL(noCorner, orEqOp<bool>(), false);

            label nMoved = 0;
            forAll(noCorner, pointI)
            {
                if (noCorner[pointI])
                {
                    isCornerPointIO.primitiveFieldRef()[pointI] = 0;
                    isFeatureEdgePointIO.primitiveFieldRef()[pointI] = 1;
                    ++nMoved;
                }
            }
            Info << "snappy feature points without an edge mesh corner,"
                 << " treated as feature edge points: "
                 << returnReduce(nMoved, sumOp<label>()) << endl;

            // Boundary points of patches snappy does not snap (e.g. the
            // background mesh's outer boundary lying on the surface) are
            // classified by their distance to the initial edges, as without
            // snappy (classifyBoundaryPoints), but with a tolerance of 0.1 of
            // their shortest edge: they are on the analytic feature, the
            // edge mesh is a polyline (reactor: 3e-6..1.3e-5 apart, while
            // distanceTolerance is ~1e-8). Otherwise they slide off it.
            const edgeMesh& iem = initEdges();
            label nAddedEdge = 0, nAddedCorner = 0;
            forAll(mesh.points(), pointI)
            {
                if (isInternalPoint[pointI] || !notSnappedPoint[pointI])
                {
                    continue;
                }
                const scalar tol = 0.1*minEdgeLengths[pointI];

                const point& pt = mesh.points()[pointI];
                point projPoint;
                label dummy, dummy2, dummy3;
                label closestEdgePointI = UNDEF_LABEL;
                findClosestEdgeInfo(pt, iem, labelList(), -1, labelList(), distanceTolerance_, projPoint, dummy, dummy2, closestEdgePointI, dummy3);

                if
                (
                    mag(pt - iem.points()[closestEdgePointI]) < tol
                 && iem.pointEdges()[closestEdgePointI].size() != 2
                )
                {
                    isCornerPointIO.primitiveFieldRef()[pointI] = 1;
                    ++nAddedCorner;
                }
                else if (mag(pt - projPoint) < tol)
                {
                    isFeatureEdgePointIO.primitiveFieldRef()[pointI] = 1;
                    ++nAddedEdge;
                }
            }
            Info << "Points of patches snappy does not snap, on the initial edges,"
                 << " added: feature edge points "
                 << returnReduce(nAddedEdge, sumOp<label>())
                 << ", corner points "
                 << returnReduce(nAddedCorner, sumOp<label>())
                 << endl << endl;
        }
    }
    else
    {
        // Initialize empty edge mesh, to avoid issues in
        // classifyBoundaryPoints()
        initEdges.reset(new edgeMesh());
        targetEdges.reset(new edgeMesh());
    }

    const label nPoints = returnReduce(mesh.nPoints(), sumOp<label>());
    Info << "Mesh includes a total of " << nPoints << " points:" << endl
         << "  - " << nInternalPoints << " internal (non-boundary) points" << endl
         << "  - " << nPoints - nInternalPoints << " boundary points" << endl
         << "Mesh minimum edge length = " << meshMinEdgeLength << endl
         << "Mesh maximum edge length = " << meshMaxEdgeLength << endl
         << "Distance tolerance = " << distanceTolerance_ << endl << endl;

    // Classify boundary points and find target corner points for feature edge snapping
    classifyBoundaryPoints
    (
        mesh,
        initEdges,
        targetEdges,
        layerPatchIds,
        smoothingPatchIds,
        isInternalPoint,
        isProcessorPoint,
        isConnectedToInternalPoint,
        isFeatureEdgePoint,
        isFeatureEdgePointIO,
        isCornerPoint,
        isCornerPointIO,
        foundClassificationDataInFiles,
        cornerPoints,
        isLayerSurfacePoint,
        isSmoothingSurfacePoint,
        isFrozenSurfacePoint,
        targetEdgeStrings,
        doBoundarySmoothing,
        distanceTolerance_
    );

    // Preparations for optional smoothing and treatment
    if ((doBoundarySmoothing) or (doLayerTreatment))
    {
        calculatePointHopsToBoundary(mesh, layerPatchIds, isInternalPoint, isConnectedToInternalPoint, pointHopsToLayerBoundary, maxLayers_ + 1);
        calculatePointHopsToBoundary(mesh, smoothingPatchIds, isInternalPoint, isConnectedToInternalPoint, pointHopsToSmoothingBoundary, 2);
        calculateBoundaryPointNormals(mesh, pointNormals, isSharpEdgePoint);
        propagateOuterNeighInfo(mesh, isInternalPoint, isLayerSurfacePoint, isOuterNeighInProc, pointToOuterPointMap, pointNormals, pointHopsToLayerBoundary, maxLayers_ + 1);
        propagateInnerNeighInfo(mesh, isSmoothingSurfacePoint, isConnectedToInternalPoint, isInnerNeighInProc, pointToInnerPointMap, pointHopsToSmoothingBoundary);

        forAll (mesh.points(), pointI)
        {
            if (isSharpEdgePoint[pointI] == true)
            {
                Pout << "WARNING: Froze a sharp boundary edge point which is not on a feature edge: pointI " << pointI << " at " << mesh.points()[pointI] << endl;
            }
        }

        closestEdgeIs.setSize(mesh.nPoints(), UNDEF_LABEL);
        closestNeighborEdgeIs.setSize(mesh.nPoints(), UNDEF_LABEL);
    }

    // Find target edge string indices for points (used in feature
    // edge snapping)
    if (doBoundarySmoothing)
    {
        forAll(mesh.points(), pointI)
        {
            if (! isFeatureEdgePoint[pointI])
            {
                continue;
            }

            point dummyPoint;
            label dummy, pointStringI, closestEdgeI, closestNeighborEdgeI;
            findClosestEdgeInfo(mesh.points()[pointI], targetEdges, labelList(), -1, targetEdgeStrings, distanceTolerance_, dummyPoint, closestEdgeI, pointStringI, dummy, closestNeighborEdgeI);
            pointStrings[pointI] = pointStringI;
            closestEdgeIs[pointI] = closestEdgeI;
            closestNeighborEdgeIs[pointI] = closestNeighborEdgeI;
        }
    }

    // Carry out smoothing iterations
    // ------------------------------

    for (label i = 0; i < centroidalIters_; ++i)
    {
        // The mesh is already at curPoints(): moved at the end of the
        // previous iteration (or unmoved, zero displacement, before the
        // first). Upstream main() also moves once per iteration.

        // Reset frozen points
        forAll(isFrozenPoint, pointI)
            isFrozenPoint[pointI] = false;

        // Recalculate point normals
        calculateBoundaryPointNormals(mesh, pointNormals, isSharpEdgePoint);

        // Update local min edge lengths
        getMeshStats(mesh, minEdgeLengths, meshMinEdgeLength, meshMaxEdgeLength, meshPerimeter);

        // Calculate new point locations using centroidal smoothing
        tmp<pointField> tCentroidalPoints = centroidalSmoothing(mesh, isInternalPoint, doBoundarySmoothing);
        pointField& centroidalPoints = tCentroidalPoints.ref();

        // Blend centroidal points with points from aspect ratio smoothing
        tmp<pointField> tNewPoints = aspectRatioSmoothing(mesh, isInternalPoint, centroidalPoints, pointNeighPoints);
        pointField& newPoints = tNewPoints.ref();

        // Constrain absolute length of jump to new coordinates, to stabilize smoothing
        constrainMaxStepLength(mesh, newPoints, maxStepLength_, relStepFrac_, minEdgeLengths);

        // Optional boundary layer treatment
        if (doLayerTreatment)
        {
            // Update neighbour coordinates and synchronize among processors
            updateNeighCoords(mesh, isOuterNeighInProc, pointToOuterPointMap, outerNeighCoords);
            // Blend orthogonal and centroidal coordinates to newPoints
            blendWithOrthogonalPoints
            (
                 mesh,
                 newPoints,
                 isInternalPoint,
                 pointHopsToLayerBoundary,
                 pointNormals,
                 outerNeighCoords,
                 layerMaxBlendingFraction_,
                 layerEdgeLength_,
                 layerExpansionRatio_,
                 minLayers_,
                 maxLayers_ + 1  // +1 for correct number of layers
            );

            // Constrain absolute length of jump to new coordinates, to stabilize smoothing
            constrainMaxStepLength(mesh, newPoints, maxStepLength_, relStepFrac_, minEdgeLengths);
        }

        if (doBoundarySmoothing)
        {
            // Update neighbour coordinates and synchronize among processors
            updateNeighCoords(mesh, isInnerNeighInProc, pointToInnerPointMap, innerNeighCoords);
            // Project boundary points
            projectBoundaryPointsToEdgesAndSurfaces
            (
                mesh,
                newPoints,
                pointNormals,
                isInternalPoint,
                isSmoothingSurfacePoint,
                isFeatureEdgePoint,
                isCornerPoint,
                cornerPoints,
                targetEdges,
                surf,
                tree,
                meshMinEdgeLength,
                targetEdgeStrings,
                pointStrings,
                isSharpEdgePoint,
                distanceTolerance_,
                closestEdgeIs,
                closestNeighborEdgeIs,
                isFrozenPoint
            );

            // Use the locations of first cell layer points for
            // projecting points to boundary surfaces
            projectPrismaticInternalPointsToSurfaces
            (
                mesh,
                newPoints,
                pointHopsToSmoothingBoundary,
                pointNormals,
                isSmoothingSurfacePoint,
                isConnectedToInternalPoint,
                isFeatureEdgePoint,
                isCornerPoint,
                pointToInnerPointMap,
                innerNeighCoords,
                internalSmoothingBlendingFraction_,
                isSharpEdgePoint
            );

            // Constrain absolute length of jump to new coordinates, to stabilize smoothing
            constrainMaxStepLength(mesh, newPoints, maxStepLength_, relStepFrac_, minEdgeLengths);
        }

        // Avoid shortening of short edge length
        restrictEdgeShortening(mesh, newPoints, minEdgeLength_, totalMinFreeze_, isFrozenPoint, isTooShortEdgePoint);

        if (edgeAngleConstraint_)
        {
            // Restrict deterioration of edge-edge angles
            restrictEdgeAngleDeterioration(mesh, newPoints, minAngle_, maxAngle_, isInternalPoint, isFrozenPoint, isTooSmallEdgeAnglePoint, isTooLargeEdgeAnglePoint);
        }

        if (faceAngleConstraint_)
        {
            // Restrict deterioration of face-face angles
            restrictFaceAngleDeterioration(mesh, cellFaces, newPoints, minAngle_, maxAngle_, isFrozenPoint, isTooSmallFaceAnglePoint, isTooLargeFaceAnglePoint);
        }

        // Freeze boundary points which are not to be smoothened
        forAll(newPoints, pointI)
        {
            if ((! isInternalPoint[pointI]) and (! isSmoothingSurfacePoint[pointI]))
            {
                isFrozenPoint[pointI] = true;
            }
        }

        // Synchronize and combine the list of frozen points
        syncPL(isFrozenPoint, orEqOp<bool>(), false);
        syncPL(isTooShortEdgePoint, orEqOp<bool>(), false);
        syncPL(isTooSmallEdgeAnglePoint, orEqOp<bool>(), false);
        syncPL(isTooLargeEdgeAnglePoint, orEqOp<bool>(), false);
        syncPL(isTooSmallFaceAnglePoint, orEqOp<bool>(), false);
        syncPL(isTooLargeFaceAnglePoint, orEqOp<bool>(), false);

        // Restore original coordinates for all frozen points
        forAll(newPoints, pointI)
        {
            if (isFrozenPoint[pointI])
            {
                newPoints[pointI] = mesh.points()[pointI];
            }
        }

        // Print iteration, statistics and residual
        const double res = calculateResidual(mesh, newPoints, isInternalPoint, maxStepLength_, relStepFrac_, minEdgeLengths);

        Info << "Smoothing iteration=" << (i + 1)
             << " nFrozenPoints=" << countAndReduceTrues(isFrozenPoint)
             << " (SE=" << countAndReduceTrues(isTooShortEdgePoint)
             << ",SEA=" << countAndReduceTrues(isTooSmallEdgeAnglePoint)
             << ",LEA=" << countAndReduceTrues(isTooLargeEdgeAnglePoint)
             << ",SFA=" << countAndReduceTrues(isTooSmallFaceAnglePoint)
             << ",LFA=" << countAndReduceTrues(isTooLargeFaceAnglePoint)
             << ") residual=" << res
             << endl;

        // The motion solver does not write the mesh itself: store the
        // coordinates as displacement and let curPoints() apply them.
        pointVectorField& disp = pointDisplacement();
        forAll(newPoints, pointI)
        {
            disp.primitiveFieldRef()[pointI] = newPoints[pointI] - points0()[pointI];
        }

        fvM.movePoints(curPoints());

        bool stopIteration = false;

        if (res < relTol_)
        {
            Info << "Residual reached relTol, stopping." << endl;
            stopIteration = true;
        }

        if (i == (centroidalIters_ - 1))
        {
            Info << "Maximum centroidalIters reached, stopping." << endl;
            stopIteration = true;
        }

        if (stopIteration)
        {
            if (debug)
            {
                // Point classification for debugging, written to the
                // current time (upstream writes these with the mesh)
                const Time& runTime = mesh.time();
                writeBoolListAsPointField(mesh, runTime, isFrozenPoint ,"isFrozenPoint");
                writeBoolListAsPointField(mesh, runTime, isFeatureEdgePoint ,"isFeatureEdgePoint");
                writeBoolListAsPointField(mesh, runTime, isCornerPoint ,"isCornerPoint");
                writeBoolListAsPointField(mesh, runTime, isSharpEdgePoint ,"isSharpEdgePoint");
                writeBoolListAsPointField(mesh, runTime, isTooShortEdgePoint, "isTooShortEdge");
                writeBoolListAsPointField(mesh, runTime, isTooSmallEdgeAnglePoint, "isTooSmallEdgeAngle");
                writeBoolListAsPointField(mesh, runTime, isTooLargeEdgeAnglePoint, "isTooLargeEdgeAngle");
                writeBoolListAsPointField(mesh, runTime, isTooSmallFaceAnglePoint, "isTooSmallFaceAngle");
                writeBoolListAsPointField(mesh, runTime, isTooLargeFaceAnglePoint, "isTooLargeFaceAngle");
            }
            break;
        }
    }
}


tmp<pointField>
newSmoothSolverMotionSolver::curPoints() const
{
    tmp<pointField> tPoints(new pointField(points0()));
    pointField& pts = tPoints.ref();
    const vectorField& disp = pointDisplacement_.primitiveField();
    forAll(pts, pointI)
    {
        pts[pointI] += disp[pointI];
    }
    return tPoints;
}


// * * * * * * * * Adapter helpers * * * * * * * * //

labelList newSmoothSolverMotionSolver::patchIdsFromDict
(
    const fvMesh& mesh,
    const dictionary& dict,
    const word& entryName,
    const bool defaultAll
)
{
    const polyBoundaryMesh& patches = mesh.boundaryMesh();
    labelHashSet patchSet(patches.size());

    if (dict.found(entryName))
    {
        const wordReList patterns(dict.lookup(entryName));
        patchSet = patches.patchSet(patterns);
    }
    else if (defaultAll)
    {
        forAll(patches, patchi)
        {
            patchSet.insert(patchi);
        }
    }

    return patchSet.sortedToc();
}

} // End namespace Foam

// ************************************************************************* //
