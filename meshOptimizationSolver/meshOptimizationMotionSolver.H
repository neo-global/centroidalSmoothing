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

Class
    Foam::meshOptimizationMotionSolver

Description
    Mesh smoothing by energy minimization: the Mesh_smoothing_3 solver of
    fprotais/Mesh_optimization (Protais, Cherchi, Livesu, "Versatile Volume
    Fitting with Automatic Feature Preservation"), vendored in external/
    with the virtual-vertex extension for polyhedral cells (see SYNC.md).

    Every cell becomes a set of tetrahedra with a reference (target) shape:
      - hexahedra, prisms, pyramids and tetrahedra with cellDecomposition
        mixed:
        the corner tetrahedra of the standard element, target = the regular
        element;
      - any other cell, and all cells with cellDecomposition polyhedral
        (default): one
        tetrahedron per face edge (face centre, edge, cell centre), i.e.
        OpenFOAM's face pyramids split along the face fan. Face and cell
        centres are virtual vertices: fixed linear combinations of the cell
        points (weights frozen so that they equal the OpenFOAM centres on the
        input); their energy gradient is passed on to the real points. The
        target puts the cell centre on the face normal through the face
        centre (non-orthogonality 0).
    The energy (Garanzha et al. foldover-free / untangling energy) is a
    barrier on the volume of these tetrahedra: a valid input stays valid,
    face pyramids stay positive.

    Boundary points: frozen with boundarySmoothing false (snappyHexMesh
    sets it for the pass before snapping). Otherwise points of the
    smoothingPatches slide on the target surface (soft plane constraint of
    the boundary faces), feature edge points slide along the target edge mesh
    (soft tangent constraint of the feature edges), corners stay. Feature
    edge and corner points come from snappyHexMesh (snappyFeatureConstraint)
    when it is registered, otherwise from their distance to the edge mesh.
    With projectBoundary true they are projected exactly at the end.

    The energy keeps the face-centre sub-tetrahedra valid but not OpenFOAM's
    face-decomposition tetrahedra (from a face point), and has no skewness or
    twist term: with qualityGuard, the mesh is checked as snappyHexMesh's
    scaleMesh does (motionSmoother::checkMesh with the meshQualityControls)
    and the displacement around each face in error that was not before is
    halved until none is left (as the rollback of salome-octree-mesher).

    Processor and other coupled patch points are not moved.

Usage
    In snapControls of snappyHexMeshDict (library libmeshOptimizationSolver.so
    in the libs of controlDict):
    \verbatim
    solver          meshOptimization;
    meshOptimizationCoeffs
    {
        maxIter             100;        // outer (Newton-like) iterations; 0: none
        maxLbfgsIter        500;        // L-BFGS iterations per outer one
        optimizationMode    untangling; // untangling | maxMinQuality
        cellDecomposition   polyhedral; // polyhedral | mixed
        polyReference       input;      // input | regular  (in-plane target)
        polyHeight          distance;   // distance | normal | apothem
        minValidEdgeLength  ...;        // default 0.1*min mesh edge length
        boundarySmoothing   true;
        smoothingPatches    (".*");     // patches whose points may slide
        useSnappyFeatures   true;
        boundaryWeight      0.01;       // Mesh_smoothing_3: 1 default, 10 strong,
                                        // 1e-3 soft (1 converges very slowly
                                        // on snapped curved surfaces)
        projectBoundary     true;
        featureTolerance    0.1;        // * local min edge length
        targetSurfacesFile  "constant/geometry/targetSurfaces.obj";
        initEdgesFile       "constant/geometry/initEdges.obj";
        targetEdgesFile     "constant/geometry/targetEdges.obj";
        nThreads            0;          // OpenMP threads, 0: OpenMP default
        verbose             false;      // log of Mesh_smoothing_3
        qualityGuard        true;       // halve the displacement around
                                        // faces made wrong (see below)
        boundarySkewnessAsInternal true; // the guard also limits boundary
                                        // faces to maxInternalSkewness (or
                                        // their skewness before), as
                                        // checkMesh does
        // meshQualityControls { ... }  // optional: overrides the checks of
                                        // the guard (default: snappy's
                                        // values, then those of
                                        // system/snappyHexMeshDict)
    }
    \endverbatim

SourceFiles
    meshOptimizationMotionSolver.C

\*---------------------------------------------------------------------------*/

#ifndef meshOptimizationMotionSolver_H
#define meshOptimizationMotionSolver_H

#include "displacementMotionSolver.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                 Class meshOptimizationMotionSolver Declaration
\*---------------------------------------------------------------------------*/

class meshOptimizationMotionSolver
:
    public displacementMotionSolver
{
    // Private data

        //- Outer iterations of Mesh_smoothing_3
        label maxIter_;

        //- L-BFGS iterations per outer iteration
        label maxLbfgsIter_;

        //- untangling (CONFORMAL) or maxMinQuality (MIN_MAXING_CONFORMAL)
        word optimizationMode_;

        //- mixed: standard elements as such, others polyhedral;
        //  polyhedral: every cell polyhedral
        word cellDecomposition_;

        //- In-plane target of the polyhedral sub-tetrahedra: input | regular
        word polyReference_;

        //- Target height of the polyhedral sub-tetrahedra:
        //  distance | normal | apothem
        word polyHeight_;

        //- Reference length for the untangling (<= 0: 0.1*min edge length)
        scalar minValidEdgeLength_;

        //- Move boundary points (false: all boundary points frozen)
        bool boundarySmoothing_;

        //- Feature edge / corner points from snappyFeatureConstraint
        bool useSnappyFeatures_;

        //- Final exact projection of the moved boundary points
        bool projectBoundary_;

        //- Weight of the boundary (and feature) terms
        scalar boundaryWeight_;

        //- Edge mesh classification tolerance, fraction of the local
        //  minimum edge length
        scalar featureTolerance_;

        fileName targetSurfacesFileName_;
        fileName initEdgesFileName_;
        fileName targetEdgesFileName_;

        //- OpenMP threads (0: OpenMP default)
        label nThreads_;

        //- Mesh_smoothing_3 log
        bool verbose_;

        //- Halve the displacement around faces made worse (skewness, face
        //  tets), see solve()
        bool qualityGuard_;

        //- The guard also applies maxInternalSkewness to boundary faces
        //  (as checkMesh)
        bool boundarySkewnessAsInternal_;


    // Private Member Functions

        void readCoeffs();

        //- Patch ids from a list of patch names/regexes (all if missing)
        labelList patchIdsFromDict(const word& entryName) const;

        //- File name relative to the case root
        fileName caseFile(const fileName& name) const;

        //- The mesh quality settings of the quality guard
        dictionary meshQualityDict() const;


public:

    //- Runtime type information
    TypeName("meshOptimization");


    // Constructors

        //- Construct from mesh and dictionary
        meshOptimizationMotionSolver
        (
            const polyMesh& mesh,
            const IOdictionary& dict
        );

        //- Construct from mesh, dictionary and displacement components
        meshOptimizationMotionSolver
        (
            const polyMesh& mesh,
            const IOdictionary& dict,
            const pointVectorField& pointDisplacement,
            const pointIOField& points0
        );


    //- Destructor
    virtual ~meshOptimizationMotionSolver() = default;


    // Member Functions

        //- Solve for motion
        virtual void solve();

        //- Return current points
        virtual tmp<pointField> curPoints() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
