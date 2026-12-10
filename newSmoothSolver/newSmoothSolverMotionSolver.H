#ifndef newSmoothSolverMotionSolver_H
#define newSmoothSolverMotionSolver_H

#include "displacementMotionSolver.H"
#include "volFields.H"
#include "fvMesh.H"
#include "fileName.H"
#include "word.H"
#include "string.H"
#include "labelList.H"

#include "argList.H"
#include "polyMesh.H"
#include "Time.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "pointFields.H"
#include "ReadFields.H"
#include "syncTools.H"
#include "meshTools.H"
#include <bits/stdc++.h> // For std::stack
#include "vectorList.H"
#include "stringListOps.H"  // For stringListOps::findMatching();
#include "ListOps.H"
#include "wordReList.H"
#include "triSurface.H"
#include "triSurfaceSearch.H"
#include "edgeMesh.H"
#include <fstream> // for fileExists

namespace Foam
{

class newSmoothSolverMotionSolver
:
    public displacementMotionSolver
{
    // Private data

    // General/user-defined values
    int intValue_;
    fileName initEdgesFileName_;
    fileName targetEdgesFileName_;
    fileName targetSurfacesFileName_;
    scalar userScalar_;
    word userWord_;
    List<string> stringList_;

    // Smoothing parameters
    scalar minEdgeLength_;
    scalar maxStepLength_;
    scalar relStepFrac_;
    bool totalMinFreeze_;

    scalar minAngle_;
    scalar maxAngle_;

    bool edgeAngleConstraint_;
    bool faceAngleConstraint_;

    scalar layerMaxBlendingFraction_;
    scalar layerEdgeLength_;
    scalar layerExpansionRatio_;

    label minLayers_;
    label maxLayers_;

    scalar internalSmoothingBlendingFraction_;
    scalar relTol_;

    label centroidalIters_;
    label writeInterval_;

    scalar distanceTolerance_;

    // centroidalSmoothing options (not in upstream smoothMesh)

    //- Smooth (project) boundary points; false: boundary points frozen,
    //  surfaces and edge meshes not read. snappy sets it false for the
    //  smoothing pass before snapping.
    bool boundarySmoothing_;

    //- Take feature edge and corner points from the snappyFeatureConstraint
    //  point field (registered by snappyHexMesh) when it is there, instead
    //  of from their distance to the initial edge mesh
    bool useSnappyFeatures_;

    // Private Member Functions

    static scalar meshMinEdgeLength(const polyMesh& mesh);

    void readCoeffs
    (
        const polyMesh& mesh,
        const dictionary& dict
    );


public:

    //- Runtime type information
    TypeName("newSmoothSolver");


    // Constructors

    //- Construct from mesh and dictionary
    newSmoothSolverMotionSolver
    (
        const polyMesh& mesh,
        const IOdictionary& dict
    );

    //- Construct from mesh, dictionary and displacement components
    newSmoothSolverMotionSolver
    (
        const polyMesh& mesh,
        const IOdictionary& dict,
        const pointVectorField& pointDisplacement,
        const pointIOField& points0
    );


    //- Destructor
    virtual ~newSmoothSolverMotionSolver() = default;


    // Member Functions

    //- Solve for motion
    virtual void solve();

    //- Return current points
    virtual tmp<pointField> curPoints() const;

    
    // Adapter helpers (the smoothing algorithm itself is the upstream
    // smoothMesh core in smoothMesh/, compiled into this library as free
    // functions, see SYNC.md)

    //- Patch ids from a list of patch names/regexes in the coefficients
    //  dictionary (counterpart of upstream getPatchIdsForOption, which reads
    //  command line options). If the entry is missing, all patches when
    //  defaultAll is true, none otherwise.
    static labelList patchIdsFromDict
    (
        const fvMesh& mesh,
        const dictionary& dict,
        const word& entryName,
        const bool defaultAll
    );

};

} // End namespace Foam

#endif

