// Local to centroidalSmoothing (not an upstream smoothMesh file).
//
// Minimal shared-memory parallel loop for the smoothing core. Used only
// for loops whose iterations are independent and write only their own
// slot, so the result does not depend on the number of threads.
//
// The number of threads is set by the motion solver from
// newSmoothSolverCoeffs/nThreads (default 1: no threads). With MPI runs,
// mind the total: processes x nThreads.

#ifndef smoothMeshThreads_H
#define smoothMeshThreads_H

#include "label.H"
#include <algorithm>
#include <thread>
#include <vector>

namespace smoothMeshThreads
{

inline int& nThreads()
{
    static int n = 1;
    return n;
}

// Call f(i) for i in [0, n), split into contiguous chunks over threads
template<class Func>
void parallelFor(const Foam::label n, const Func& f)
{
    // At least ~2000 iterations per thread
    const int nt = std::max
    (
        1,
        std::min<int>(nThreads(), int(n/2000) + 1)
    );

    if (nt == 1)
    {
        for (Foam::label i = 0; i < n; ++i) f(i);
        return;
    }

    const Foam::label chunk = (n + nt - 1)/nt;
    std::vector<std::thread> threads;
    threads.reserve(nt - 1);
    for (int t = 1; t < nt; ++t)
    {
        const Foam::label begin = t*chunk;
        const Foam::label end = std::min(n, begin + chunk);
        threads.emplace_back
        (
            [&f, begin, end]()
            {
                for (Foam::label i = begin; i < end; ++i) f(i);
            }
        );
    }
    for (Foam::label i = 0; i < std::min(n, chunk); ++i) f(i);
    for (auto& t : threads) t.join();
}

} // End namespace smoothMeshThreads

#endif
