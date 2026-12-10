// poly_decomposition.h: decomposition of polyhedra (3D) and polygons (2D) into sub-simplices for
// the SALOME smoothing drivers (mo_optimize, msq_optimize). Header only, no dependency.
//
// Polyhedron (faces oriented outward): one tetrahedron (face centre f, b, a, cell centre c) per face
// edge a->b, i.e. the face pyramids of OpenFOAM split along the face fan. The centres are fixed linear
// combinations of the cell nodes, with weights frozen on the input geometry so that, initially, they are
// exactly the OpenFOAM centres (face: area-weighted centroid of the fan triangles from the node average;
// cell: volume-weighted centroid of the face pyramids from the average of the face centres). A smoother
// evaluates its energy on the sub-tetrahedra and applies the chain rule to the real nodes.
//
// Reference (target) shape of a sub-tetrahedron, columns W = [b-f, a-f, c-f] of the ideal element:
//   in-plane : the face triangle (f, b, a) as in the input, projected on the face plane ("input"),
//              or the triangle of the regular polygon with the mean edge length of the face ("regular");
//   height   : the cell centre on the face normal through f (orthogonal cell centres: OpenFOAM
//              non-orthogonality 0), at the input distance |c-f| ("dist") or its normal part ("normal").
// Polygon (2D, nodes in order): one triangle (f, a, b) per edge, f = area-weighted centroid (frozen weights),
// reference = triangle of the regular polygon (or the input triangle).
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <string>
#include <utility>
#include <vector>

namespace poly_decomposition {

typedef std::array<double, 3> P3;
inline P3 operator+(const P3& a, const P3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
inline P3 operator-(const P3& a, const P3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
inline P3 operator*(double s, const P3& a) { return {s * a[0], s * a[1], s * a[2]}; }
inline double dot(const P3& a, const P3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline P3 cross(const P3& a, const P3& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
inline double norm(const P3& a) { return std::sqrt(dot(a, a)); }

typedef std::vector<std::pair<std::size_t, double>> Weights;   // node -> weight (sum 1)

struct Options {
    bool regular = false;   // in-plane reference: regular polygon instead of the input face
    bool normalHeight = false; // reference height: normal distance instead of |c - f|
    bool apothemHeight = false; // reference height: apothem of the regular face (cube-like cells; tests)
    static Options from_env() {
        Options o;
        const char* r = std::getenv("POLY_REF");
        o.regular = r && std::string(r) == "regular";
        const char* h = std::getenv("POLY_HEIGHT");
        o.normalHeight = h && std::string(h) == "normal";
        o.apothemHeight = h && std::string(h) == "apothem";
        return o;
    }
};

struct SubSimplex {
    // corners: >= 0 real node, -1 - k virtual centre k of the cell (Decomposition::centres)
    std::array<long, 4> corner;
    std::array<P3, 4> ref;   // reference coordinates of the corners (ref[0] = 0)
};

struct Decomposition {
    std::vector<Weights> centres;        // virtual centres of the cell (faces..., then the cell centre in 3D)
    std::vector<SubSimplex> simplices;   // tetrahedra (3D) or triangles (2D, corner[3] unused)
    std::size_t nbNonPositive = 0;       // input sub-simplices with a non-positive volume (left out)
};

inline P3 combine(const Weights& w, const std::vector<P3>& X) {
    P3 p = {0, 0, 0};
    for (auto& nw : w) p = p + nw.second * X[nw.first];
    return p;
}

// centroid of a polygon as OpenFOAM computes it (fan from the node average, projected-area weights), as
// node weights; area vector returned in S
inline Weights face_centre(const std::vector<std::size_t>& f, const std::vector<P3>& X, P3& S) {
    const std::size_t m = f.size();
    P3 pa = {0, 0, 0};
    for (auto v : f) pa = pa + X[v];
    pa = (1. / double(m)) * pa;
    std::vector<double> a(m);
    double sumA = 0;
    S = {0, 0, 0};
    std::vector<P3> nt(m);
    for (std::size_t i = 0; i < m; ++i) { nt[i] = cross(X[f[i]] - pa, X[f[(i + 1) % m]] - pa); S = S + nt[i]; }
    S = 0.5 * S;
    // OpenFOAM face::areaAndCentre: weights = triangle areas projected on the face normal
    const double sn = norm(S);
    for (std::size_t i = 0; i < m; ++i) { a[i] = sn > 0 ? dot(nt[i], (1. / sn) * S) : 0.; sumA += a[i]; }
    std::vector<double> w(m, 0.);
    if (sumA <= 0) { for (auto& x : w) x = 1. / double(m); }
    else for (std::size_t i = 0; i < m; ++i) {
        double t = a[i] / sumA / 3.;    // (pa + p_i + p_i+1) / 3, pa = mean of the nodes
        for (auto& x : w) x += t / double(m);
        w[i] += t; w[(i + 1) % m] += t;
    }
    Weights r;
    for (std::size_t i = 0; i < m; ++i) r.push_back({f[i], w[i]});
    return r;
}

inline void merge(Weights& w) {
    std::sort(w.begin(), w.end());
    Weights r;
    for (auto& x : w) { if (!r.empty() && r.back().first == x.first) r.back().second += x.second; else r.push_back(x); }
    w.swap(r);
}

inline double det3(const P3& a, const P3& b, const P3& c) { return dot(cross(a, b), c); }

// polyhedron given by its faces (outward)
inline Decomposition polyhedron(const std::vector<std::vector<std::size_t>>& faces, const std::vector<P3>& X,
                                const Options& opt) {
    Decomposition d;
    const std::size_t nf = faces.size();
    std::vector<P3> fc(nf), S(nf);
    for (std::size_t i = 0; i < nf; ++i) {
        d.centres.push_back(face_centre(faces[i], X, S[i]));
        fc[i] = combine(d.centres.back(), X);
    }
    P3 ce = {0, 0, 0};
    for (auto& p : fc) ce = ce + p;
    ce = (1. / double(nf)) * ce;
    std::vector<double> V(nf);
    double sumV = 0;
    for (std::size_t i = 0; i < nf; ++i) { V[i] = std::max(dot(S[i], fc[i] - ce) / 3., 0.); sumV += V[i]; }
    Weights cw;
    for (std::size_t i = 0; i < nf; ++i) {
        double b = sumV > 0 ? V[i] / sumV : 1. / double(nf);
        for (auto& nw : d.centres[i]) cw.push_back({nw.first, nw.second * (0.75 * b + 0.25 / double(nf))});
    }
    merge(cw);
    d.centres.push_back(cw);
    const P3 c = combine(cw, X);
    const long cIdx = -1 - long(nf);
    for (std::size_t i = 0; i < nf; ++i) {
        const auto& f = faces[i];
        const std::size_t m = f.size();
        double sa = norm(S[i]);
        P3 n = sa > 0 ? (1. / sa) * S[i] : P3{0, 0, 1};
        double perim = 0;
        for (std::size_t k = 0; k < m; ++k) perim += norm(X[f[(k + 1) % m]] - X[f[k]]);
        const double edge = perim / double(m);
        double h = opt.normalHeight ? std::abs(dot(c - fc[i], n)) : norm(c - fc[i]);
        if (opt.apothemHeight) h = edge / (2. * std::tan(M_PI / double(m)));
        h = std::max(h, 1e-3 * edge);
        P3 e1 = std::abs(n[0]) < 0.9 ? cross(n, P3{1, 0, 0}) : cross(n, P3{0, 1, 0});
        e1 = (1. / norm(e1)) * e1;
        P3 e2 = cross(n, e1);
        const double R = edge / (2. * std::sin(M_PI / double(m)));
        for (std::size_t k = 0; k < m; ++k) {
            std::size_t a = f[k], b = f[(k + 1) % m];
            // input sub-tetrahedron (f, b, a, c): positive for an outward face and c inside
            if (det3(X[b] - fc[i], X[a] - fc[i], c - fc[i]) <= 0) { ++d.nbNonPositive; continue; }
            P3 ra, rb;
            bool reg = opt.regular;
            if (!reg) {
                P3 pa = X[a] - fc[i], pb = X[b] - fc[i];
                ra = pa - dot(pa, n) * n; rb = pb - dot(pb, n) * n;
                if (!(det3(rb, ra, -h * n) > 1e-3 * h * edge * edge)) reg = true;   // non-convex corner
            }
            if (reg) {
                double ta = 2. * M_PI * double(k) / double(m), tb = 2. * M_PI * double(k + 1) / double(m);
                ra = R * std::cos(ta) * e1 + R * std::sin(ta) * e2;
                rb = R * std::cos(tb) * e1 + R * std::sin(tb) * e2;
            }
            SubSimplex s;
            s.corner = {-1 - long(i), long(b), long(a), cIdx};
            s.ref = {P3{0, 0, 0}, rb, ra, -h * n};
            d.simplices.push_back(s);
        }
    }
    return d;
}

// polygon (2D surface element), nodes in order; nrm: orientation of the surface at the element
inline Decomposition polygon(const std::vector<std::size_t>& f, const std::vector<P3>& X, const Options& opt) {
    Decomposition d;
    P3 S;
    d.centres.push_back(face_centre(f, X, S));
    const P3 fc = combine(d.centres[0], X);
    const std::size_t m = f.size();
    double sa = norm(S);
    P3 n = sa > 0 ? (1. / sa) * S : P3{0, 0, 1};
    P3 e1 = std::abs(n[0]) < 0.9 ? cross(n, P3{1, 0, 0}) : cross(n, P3{0, 1, 0});
    e1 = (1. / norm(e1)) * e1;
    P3 e2 = cross(n, e1);
    double perim = 0;
    for (std::size_t k = 0; k < m; ++k) perim += norm(X[f[(k + 1) % m]] - X[f[k]]);
    const double edge = perim / double(m), R = edge / (2. * std::sin(M_PI / double(m)));
    for (std::size_t k = 0; k < m; ++k) {
        std::size_t a = f[k], b = f[(k + 1) % m];
        if (dot(cross(X[a] - fc, X[b] - fc), n) <= 0) { ++d.nbNonPositive; continue; }
        P3 ra, rb;
        bool reg = opt.regular;
        if (!reg) {
            P3 pa = X[a] - fc, pb = X[b] - fc;
            ra = pa - dot(pa, n) * n; rb = pb - dot(pb, n) * n;
        }
        if (reg) {
            double ta = 2. * M_PI * double(k) / double(m), tb = 2. * M_PI * double(k + 1) / double(m);
            ra = R * std::cos(ta) * e1 + R * std::sin(ta) * e2;
            rb = R * std::cos(tb) * e1 + R * std::sin(tb) * e2;
        }
        SubSimplex s;
        s.corner = {-1, long(a), long(b), 0};
        s.ref = {P3{0, 0, 0}, ra, rb, P3{0, 0, 0}};
        d.simplices.push_back(s);
    }
    return d;
}

} // namespace poly_decomposition
