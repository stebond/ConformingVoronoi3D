// conforming_engine.cpp
// Native engine for Voronoi grids conforming to geological surfaces (PLY surfaces, box domain, region labels).
//
// Energy   E = E_CVT + lam*V_cut + mu*P_face + nu*P_vol      (unit box [0,1]^3)
//   E_CVT : exact  sum_i int_{cell i} |y - x_i|^2 dy
//   V_cut : volume of cells (and, for the gradient, shift of faces) lying on the wrong side of the surfaces; every surface is
//           represented around the cell by a smooth LOCAL PLANE (Gaussian-weighted barycentre and normal of the surface samples
//           around the surface point nearest to the seed / face centre); the plane is re-estimated at every evaluation and is
//           NOT differentiated (frozen-plane gradient)
//   P_face: (1/Nf) sum_f ( max(0, tau*Aref - A_f)/Aref )^2    (penalises small Voronoi faces)
//   P_vol : (1/N)  sum_i ( m_i/mbar - 1 )^2                    (cell volume uniformity)
// The analytic gradient is exact for E_CVT, P_vol, P_face and (for planar surfaces) V_cut.
//
// Cells come from Voro++ (patched copy shipped with the Voronoi3D plugin: errors throw instead of exit()).
// Plain C interface (ctypes); the cell loop and the face loop run on several threads with OpenMP.
//
// Author: Stefano Bondua' (Univ. of Bologna) - generated with Claude.
#include <unordered_map>
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "voro/cell.hh"
#include "voro/c_loops.hh"
#include "voro/container.hh"
#include "voro/pre_container.hh"
#include "voro/v_compute.hh"
#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(_WIN32)
#define CE_API extern "C" __declspec(dllexport)
#else
#define CE_API extern "C" __attribute__((visibility("default")))
#endif

static std::string g_last_error;
CE_API const char *ce_last_error() { return g_last_error.c_str(); }
namespace {

// ------------------------------------------------------------------------------------------------------ small vector type
struct V3 {
    double x, y, z;
    V3() : x(0), y(0), z(0) {}
    V3(double a, double b, double c) : x(a), y(b), z(c) {}
    double &operator[](int i) { return i == 0 ? x : (i == 1 ? y : z); }
    double operator[](int i) const { return i == 0 ? x : (i == 1 ? y : z); }
};
inline V3 operator+(const V3 &a, const V3 &b) { return V3(a.x + b.x, a.y + b.y, a.z + b.z); }
inline V3 operator-(const V3 &a, const V3 &b) { return V3(a.x - b.x, a.y - b.y, a.z - b.z); }
// domain box [0,bx]x[0,by]x[0,bz] (normalised so that bx*by*bz = 1; default unit cube). One engine at a time per process.
static V3 g_box(1.0, 1.0, 1.0);
inline V3 operator*(double s, const V3 &a) { return V3(s * a.x, s * a.y, s * a.z); }
inline V3 &operator+=(V3 &a, const V3 &b) { a.x += b.x; a.y += b.y; a.z += b.z; return a; }
inline double dot(const V3 &a, const V3 &b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline V3 cross(const V3 &a, const V3 &b) { return V3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x); }
inline double norm(const V3 &a) { return std::sqrt(dot(a, a)); }

// ------------------------------------------------------------------------------------------------------ static kd-tree
struct KD {
    const double *pts = nullptr;
    int n = 0;
    std::vector<int> idx;
    double far2 = 1e300, apx = 1.0;      // far queries (nearest sample farther than sqrt(far2)) accept a (1+eps)-approximate neighbour
    struct Node { int lo, hi, left, right; double mn[3], mx[3]; };
    std::vector<Node> nodes;

    void build(const double *p, int n_) {
        pts = p; n = n_; idx.resize(n); for (int i = 0; i < n; ++i) idx[i] = i;
        nodes.clear(); nodes.reserve(2 * (n / 4 + 2));
        if (n > 0) rec(0, n);
    }
    int rec(int lo, int hi) {
        int id = (int)nodes.size(); nodes.push_back(Node());
        Node nd; nd.lo = lo; nd.hi = hi; nd.left = nd.right = -1;
        for (int a = 0; a < 3; ++a) { nd.mn[a] = 1e300; nd.mx[a] = -1e300; }
        for (int k = lo; k < hi; ++k) for (int a = 0; a < 3; ++a) { double v = pts[3 * idx[k] + a]; nd.mn[a] = std::min(nd.mn[a], v); nd.mx[a] = std::max(nd.mx[a], v); }
        if (hi - lo > 8) {
            int ax = 0; for (int a = 1; a < 3; ++a) if (nd.mx[a] - nd.mn[a] > nd.mx[ax] - nd.mn[ax]) ax = a;
            int mid = (lo + hi) / 2;
            std::nth_element(idx.begin() + lo, idx.begin() + mid, idx.begin() + hi, [&](int a, int b) { return pts[3 * a + ax] < pts[3 * b + ax]; });
            int l = rec(lo, mid), r = rec(mid, hi); nd.left = l; nd.right = r;
        }
        nodes[id] = nd; return id;
    }
    inline double boxd2(const Node &nd, const V3 &q) const {
        double d2 = 0;
        for (int a = 0; a < 3; ++a) { double v = q[a]; double t = v < nd.mn[a] ? nd.mn[a] - v : (v > nd.mx[a] ? v - nd.mx[a] : 0.0); d2 += t * t; }
        return d2;
    }
    void nn_rec(int ni, const V3 &q, int &best, double &bd2) const {
        const Node &nd = nodes[ni];
        if (nd.left < 0) {
            for (int k = nd.lo; k < nd.hi; ++k) {
                int j = idx[k]; double dx = pts[3 * j] - q.x, dy = pts[3 * j + 1] - q.y, dz = pts[3 * j + 2] - q.z;
                double d2 = dx * dx + dy * dy + dz * dz; if (d2 < bd2) { bd2 = d2; best = j; }
            }
            return;
        }
        double dl = boxd2(nodes[nd.left], q), dr = boxd2(nodes[nd.right], q);
        int first = dl <= dr ? nd.left : nd.right, second = dl <= dr ? nd.right : nd.left; double ds = dl <= dr ? dr : dl;
        nn_rec(first, q, best, bd2);
        if (ds < bd2 * (bd2 > far2 ? apx : 1.0)) nn_rec(second, q, best, bd2);
    }
    int nearest(const V3 &q, double *d2out = nullptr) const {
        int best = -1; double bd2 = 1e300; if (n > 0) nn_rec(0, q, best, bd2);
        if (d2out) *d2out = bd2; return best;
    }
    void knn_rec(int ni, const V3 &q, int k, int *oi, double *od, int &cnt) const {
        const Node &nd = nodes[ni];
        if (nd.left < 0) {
            for (int t = nd.lo; t < nd.hi; ++t) {
                int j = idx[t]; double dx = pts[3 * j] - q.x, dy = pts[3 * j + 1] - q.y, dz = pts[3 * j + 2] - q.z;
                double d2 = dx * dx + dy * dy + dz * dz;
                if (cnt < k || d2 < od[cnt - 1]) {
                    int p = (cnt < k) ? cnt++ : k - 1;
                    while (p > 0 && od[p - 1] > d2) { od[p] = od[p - 1]; oi[p] = oi[p - 1]; --p; }
                    od[p] = d2; oi[p] = j;
                }
            }
            return;
        }
        double dl = boxd2(nodes[nd.left], q), dr = boxd2(nodes[nd.right], q);
        int first = dl <= dr ? nd.left : nd.right, second = dl <= dr ? nd.right : nd.left; double ds = dl <= dr ? dr : dl;
        knn_rec(first, q, k, oi, od, cnt);
        if (cnt < k || ds < od[cnt - 1]) knn_rec(second, q, k, oi, od, cnt);
    }
    int knn(const V3 &q, int k, int *oi, double *od) const { int cnt = 0; if (n > 0) knn_rec(0, q, k, oi, od, cnt); return cnt; }
    void rad_rec(int ni, const V3 &q, double r2, std::vector<int> &out) const {
        const Node &nd = nodes[ni];
        if (boxd2(nd, q) > r2) return;
        if (nd.left < 0) {
            for (int t = nd.lo; t < nd.hi; ++t) {
                int j = idx[t]; double dx = pts[3 * j] - q.x, dy = pts[3 * j + 1] - q.y, dz = pts[3 * j + 2] - q.z;
                if (dx * dx + dy * dy + dz * dz <= r2) out.push_back(j);
            }
            return;
        }
        rad_rec(nd.left, q, r2, out); rad_rec(nd.right, q, r2, out);
    }
    void radius(const V3 &q, double r, std::vector<int> &out) const { out.clear(); if (n > 0) rad_rec(0, q, r * r, out); }
};

// ------------------------------------------------------------------------------------------------------ surfaces
struct Surface {
    std::vector<double> pts, nr;
    KD tree;
    double sigma = 0.05;
    double spacing = 0.01;          // typical distance between neighbouring samples
    double area = 0.0;              // total area of the surface (0: estimated from the sample spacing)
    int vref = -1, vsign = 0;       // surface exists only where side(surface vref) == vsign (pieces ending on a fault); vref<0: everywhere

    V3 P(int i) const { return V3(pts[3 * i], pts[3 * i + 1], pts[3 * i + 2]); }
    V3 N(int i) const { return V3(nr[3 * i], nr[3 * i + 1], nr[3 * i + 2]); }
    double sdist(const V3 &x, int &i) const { i = tree.nearest(x); return dot(x - P(i), N(i)); }
    double side(const V3 &x) const { int i; return sdist(x, i) >= 0.0 ? 1.0 : -1.0; }
    void plane_near(const V3 &xp, V3 &q, V3 &n) const {
        int ix[8]; double d2[8]; int c = tree.knn(xp, 8, ix, d2); q = V3(); n = V3();
        for (int t = 0; t < c; ++t) { q += P(ix[t]); n += N(ix[t]); }
        q = (1.0 / c) * q; n = (1.0 / norm(n)) * n;
    }
    // smooth local plane around the surface point nearest to x
    void plane_gauss(const V3 &x, V3 &q, V3 &n) const {
        int i; double d = sdist(x, i); V3 xp = x - d * N(i);
        std::vector<int> ix; tree.radius(xp, 3.0 * sigma, ix);
        if (ix.size() < 5) { plane_near(xp, q, n); return; }
        double wsum = 0.0; q = V3(); n = V3();
        for (int j : ix) { V3 p = P(j); V3 dd = p - xp; double w = std::exp(-dot(dd, dd) / (2.0 * sigma * sigma)); wsum += w; q += w * p; n += w * N(j); }
        q = (1.0 / wsum) * q; n = (1.0 / norm(n)) * n;
    }
};

struct Engine {
    int K = 0;
    std::vector<Surface> surf;
};

// side labels at a point (K entries in {-1,0,+1}; 0 = surface not applicable here)
inline void sides_at(const Engine &E, const V3 &x, int *out) {
    double raw[16];
    for (int k = 0; k < E.K; ++k) raw[k] = E.surf[k].side(x);
    for (int k = 0; k < E.K; ++k) {
        const Surface &s = E.surf[k];
        out[k] = (s.vref >= 0 && raw[s.vref] * s.vsign <= 0.0) ? 0 : (int)raw[k];
    }
}

// ------------------------------------------------------------------------------------------------------ convex polyhedron clipping
typedef std::vector<V3> Poly;
typedef std::vector<Poly> Polyhedron;

double polyhedron_volume(const Polyhedron &P) {
    V3 o; int c = 0;
    for (const Poly &f : P) for (const V3 &v : f) { o += v; ++c; }
    if (c == 0) return 0.0; o = (1.0 / c) * o;
    double vol = 0.0;
    for (const Poly &f : P) for (size_t k = 1; k + 1 < f.size(); ++k)
        vol += std::fabs(dot(f[0] - o, cross(f[k] - o, f[k + 1] - o))) / 6.0;
    return vol;
}

// keep {s*(p-C).N >= 0}; returns false if the polyhedron becomes empty
bool clip_polyhedron(Polyhedron &P, const V3 &C, const V3 &N, double s) {
    Polyhedron out; std::vector<V3> cap;
    for (const Poly &f : P) {
        Poly g; size_t m = f.size();
        for (size_t a = 0; a < m; ++a) {
            const V3 &p = f[a], &q = f[(a + 1) % m];
            double dp = s * dot(p - C, N), dq = s * dot(q - C, N);
            if (dp >= 0.0) g.push_back(p);
            if (dp >= 0.0 && dp < 1e-14) cap.push_back(p);
            if (dp * dq < 0.0) { V3 x = p + (dp / (dp - dq)) * (q - p); g.push_back(x); cap.push_back(x); }
        }
        if (g.size() >= 3) out.push_back(g);
    }
    // cap polygon on the cutting plane
    std::vector<V3> u;
    for (const V3 &p : cap) { bool dup = false; for (const V3 &w : u) if (norm(p - w) < 1e-11) { dup = true; break; } if (!dup) u.push_back(p); }
    if (u.size() >= 3) {
        V3 c; for (const V3 &p : u) c += p; c = (1.0 / u.size()) * c;
        V3 e1 = std::fabs(N.x) < 0.9 ? cross(N, V3(1, 0, 0)) : cross(N, V3(0, 1, 0)); e1 = (1.0 / norm(e1)) * e1; V3 e2 = cross(N, e1);
        std::vector<std::pair<double, int>> ang;
        for (size_t t = 0; t < u.size(); ++t) ang.push_back({std::atan2(dot(u[t] - c, e2), dot(u[t] - c, e1)), (int)t});
        std::sort(ang.begin(), ang.end()); Poly capf; for (auto &a : ang) capf.push_back(u[a.second]);
        out.push_back(capf);
    }
    P.swap(out);
    return !P.empty();
}

// volume of the convex cell lying outside the region {S_k*(x-C_k).N_k >= 0 for all k}
double wrong_multi(const Polyhedron &cell, double vol0, const std::vector<V3> &C, const std::vector<V3> &N, const std::vector<double> &S) {
    Polyhedron cur = cell; bool clipped = false;
    for (size_t k = 0; k < C.size(); ++k) {
        double dmin = 1e300, dmax = -1e300;
        for (const Poly &f : cur) for (const V3 &v : f) { double d = S[k] * dot(v - C[k], N[k]); dmin = std::min(dmin, d); dmax = std::max(dmax, d); }
        if (dmin >= -1e-9) continue;
        if (dmax <= 1e-12) return vol0;
        if (!clip_polyhedron(cur, C[k], N[k], S[k])) return vol0;
        clipped = true;
    }
    if (!clipped) return 0.0;
    return std::max(vol0 - polyhedron_volume(cur), 0.0);
}

Poly clip_poly(Poly F, const std::vector<V3> &C, const std::vector<V3> &N, const std::vector<double> &S) {
    for (size_t k = 0; k < C.size(); ++k) {
        if (F.size() < 3) return Poly();
        Poly out; size_t m = F.size(); std::vector<double> d(m);
        for (size_t a = 0; a < m; ++a) d[a] = S[k] * dot(F[a] - C[k], N[k]);
        for (size_t a = 0; a < m; ++a) {
            const V3 &p = F[a], &q = F[(a + 1) % m]; double dp = d[a], dq = d[(a + 1) % m];
            if (dp >= 0.0) out.push_back(p);
            if (dp * dq < 0.0) out.push_back(p + (dp / (dp - dq)) * (q - p));
        }
        F.swap(out);
    }
    return F.size() >= 3 ? F : Poly();
}

void poly_moment(const Poly &F, double &A, V3 &M) {
    A = 0.0; M = V3();
    if (F.size() < 3) return;
    for (size_t k = 1; k + 1 < F.size(); ++k) {
        double a = 0.5 * norm(cross(F[k] - F[0], F[k + 1] - F[0]));
        A += a; M += (a / 3.0) * (F[0] + F[k] + F[k + 1]);
    }
}

// ------------------------------------------------------------------------------------------------------ per-cell data
struct CellData {
    std::vector<V3> v;                       // vertices (absolute)
    std::vector<std::vector<int>> faces;     // vertex indices per face
    std::vector<int> nb;                     // neighbour id per face (>=0 seed, <0 wall -1..-6)
    std::vector<std::vector<int>> vfaces;    // faces incident to each vertex
    double vol = 0, ecvt = 0, wv = 0, asp = 1; V3 cen;
    bool ok = false;
};

void sym_eigs(double a[3][3], double ev[3]) {                 // Jacobi, symmetric 3x3
    for (int sweep = 0; sweep < 30; ++sweep) {
        double off = a[0][1] * a[0][1] + a[0][2] * a[0][2] + a[1][2] * a[1][2];
        if (off < 1e-300) break;
        for (int p = 0; p < 2; ++p) for (int q = p + 1; q < 3; ++q) {
            if (std::fabs(a[p][q]) < 1e-300) continue;
            double th = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
            double t = (th >= 0 ? 1.0 : -1.0) / (std::fabs(th) + std::sqrt(th * th + 1.0)), c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
            for (int k = 0; k < 3; ++k) { double akp = a[k][p], akq = a[k][q]; a[k][p] = c * akp - s * akq; a[k][q] = s * akp + c * akq; }
            for (int k = 0; k < 3; ++k) { double apk = a[p][k], aqk = a[q][k]; a[p][k] = c * apk - s * aqk; a[q][k] = s * apk + c * aqk; }
        }
    }
    ev[0] = a[0][0]; ev[1] = a[1][1]; ev[2] = a[2][2]; std::sort(ev, ev + 3);
}

inline bool inv3(const double m[3][3], double r[3][3]) {
    double det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    if (std::fabs(det) < 1e-300) return false;
    double id = 1.0 / det;
    r[0][0] = (m[1][1] * m[2][2] - m[1][2] * m[2][1]) * id; r[0][1] = (m[0][2] * m[2][1] - m[0][1] * m[2][2]) * id; r[0][2] = (m[0][1] * m[1][2] - m[0][2] * m[1][1]) * id;
    r[1][0] = (m[1][2] * m[2][0] - m[1][0] * m[2][2]) * id; r[1][1] = (m[0][0] * m[2][2] - m[0][2] * m[2][0]) * id; r[1][2] = (m[0][2] * m[1][0] - m[0][0] * m[1][2]) * id;
    r[2][0] = (m[1][0] * m[2][1] - m[1][1] * m[2][0]) * id; r[2][1] = (m[0][1] * m[2][0] - m[0][0] * m[2][1]) * id; r[2][2] = (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * id;
    return true;
}
inline double det3(const double m[3][3]) {
    return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
}

// generator point of the bisector face with neighbour id q (seed or wall mirror image of seed i)
inline V3 generator(const double *P, int i, int q, int &owner, int &flip) {
    V3 xi(P[3 * i], P[3 * i + 1], P[3 * i + 2]);
    if (q >= 0) { owner = q; flip = -1; return V3(P[3 * q], P[3 * q + 1], P[3 * q + 2]); }
    int w = -q - 1, ax = w / 2; double wall = (w % 2 == 0) ? 0.0 : g_box[ax];
    V3 g = xi; g[ax] = 2.0 * wall - xi[ax]; owner = i; flip = ax; return g;
}

// accumulate the gradient of a functional w.r.t. a Voronoi vertex v (dE/dv = G) onto the generating seeds
void vertex_to_seeds(const CellData &cd, int i, int vidx, const V3 &G, const double *P, double *g) {
    const std::vector<int> &inc = cd.vfaces[vidx]; int m = (int)inc.size();
    if (m < 3) return;
    V3 p0(P[3 * i], P[3 * i + 1], P[3 * i + 2]); V3 v = cd.v[vidx];
    int best[3] = {inc[0], inc[1], inc[2]};
    if (m > 3) {
        double bd = -1;
        for (int a = 0; a < m; ++a) for (int b = a + 1; b < m; ++b) for (int c = b + 1; c < m; ++c) {
            int o, f; V3 g1 = generator(P, i, cd.nb[inc[a]], o, f), g2 = generator(P, i, cd.nb[inc[b]], o, f), g3 = generator(P, i, cd.nb[inc[c]], o, f);
            double M[3][3] = {{g1.x - p0.x, g1.y - p0.y, g1.z - p0.z}, {g2.x - p0.x, g2.y - p0.y, g2.z - p0.z}, {g3.x - p0.x, g3.y - p0.y, g3.z - p0.z}};
            double d = std::fabs(det3(M)); if (d > bd) { bd = d; best[0] = inc[a]; best[1] = inc[b]; best[2] = inc[c]; }
        }
    }
    int own[3], flp[3]; V3 gp[3];
    for (int k = 0; k < 3; ++k) gp[k] = generator(P, i, cd.nb[best[k]], own[k], flp[k]);
    double M[3][3] = {{gp[0].x - p0.x, gp[0].y - p0.y, gp[0].z - p0.z}, {gp[1].x - p0.x, gp[1].y - p0.y, gp[1].z - p0.z}, {gp[2].x - p0.x, gp[2].y - p0.y, gp[2].z - p0.z}};
    double Mi[3][3]; if (!inv3(M, Mi)) return;
    double s[3];
    for (int b = 0; b < 3; ++b) s[b] = Mi[0][b] * G.x + Mi[1][b] * G.y + Mi[2][b] * G.z;     // s_b = sum_a Minv[a][b] G_a
    V3 c0 = (s[0] + s[1] + s[2]) * (v - p0);
    g[3 * i] += c0.x; g[3 * i + 1] += c0.y; g[3 * i + 2] += c0.z;
    for (int k = 0; k < 3; ++k) {
        V3 c = s[k] * (gp[k] - v);
        if (flp[k] >= 0) c[flp[k]] = -c[flp[k]];
        g[3 * own[k]] += c.x; g[3 * own[k] + 1] += c.y; g[3 * own[k] + 2] += c.z;
    }
}

}  // namespace

// ====================================================================================================== C interface
CE_API void *ce_create(int K) {
    if (K < 1 || K > 16) return nullptr;
    g_box = V3(1.0, 1.0, 1.0); Engine *e = new Engine(); e->K = K; e->surf.resize(K); return e;
}
CE_API void ce_free(void *h) { delete static_cast<Engine *>(h); }
static int install_surface(Engine *e, int k, int64_t ns, const double *pts, const double *nr, double sigma, int vref, int vsign, double area) {
    if (!e || k < 0 || k >= e->K || ns < 5) return 1;
    Surface &s = e->surf[k]; s.pts.assign(pts, pts + 3 * ns); s.nr.assign(nr, nr + 3 * ns);
    s.sigma = sigma; s.vref = vref; s.vsign = vsign; s.tree.build(s.pts.data(), (int)ns);
    { // typical sample spacing (mean nearest-neighbour distance)
      int step = std::max<int>(1, (int)(ns / 200)); double sum = 0; int c = 0;
      for (int64_t i = 0; i < ns; i += step) { int ix[2]; double d2[2]; if (s.tree.knn(V3(pts[3 * i], pts[3 * i + 1], pts[3 * i + 2]), 2, ix, d2) == 2) { sum += std::sqrt(d2[1]); ++c; } }
      double sp = c ? sum / c : 0.01; s.spacing = sp; s.tree.far2 = 1e300; s.tree.apx = 1.0;     // exact nearest sample
      s.area = area > 0.0 ? area : (double)ns * 4.0 * sp * sp; }
    return 0;
}
CE_API int ce_set_surface(void *h, int k, int64_t ns, const double *pts, const double *nr, double sigma, int vref, int vsign) {
    return install_surface(static_cast<Engine *>(h), k, ns, pts, nr, sigma, vref, vsign, 0.0);
}
CE_API int ce_sides(void *h, int64_t m, const double *X, int *out) {      // labels of m points (m*K ints)
    Engine *e = static_cast<Engine *>(h); if (!e) return 1;
#pragma omp parallel for schedule(static)
    for (int64_t t = 0; t < m; ++t) sides_at(*e, V3(X[3 * t], X[3 * t + 1], X[3 * t + 2]), out + (int64_t)t * e->K);
    return 0;
}
CE_API int ce_sdist(void *h, int k, int64_t m, const double *X, double *d, int *idx) {   // signed distance to surface k (nearest sample)
    Engine *e = static_cast<Engine *>(h); if (!e || k < 0 || k >= e->K) return 1;
#pragma omp parallel for schedule(static)
    for (int64_t t = 0; t < m; ++t) { int i; d[t] = e->surf[k].sdist(V3(X[3 * t], X[3 * t + 1], X[3 * t + 2]), i); if (idx) idx[t] = i; }
    return 0;
}

// Energy and gradient.
//   P    : n*3 seeds inside the unit box          S : n*K labels (-1,0,+1)
//   w[4] : lam, mu, nu, tau                        Aref : reference face area
//   grad : n*3 (or null)                           info : [E, Ecvt, Vcut, Pface, Pvol, nfaces, 0, 0]
//   cell : n*5 (or null) = volume, wrong volume, aspect, faces per cell (seed-seed), 0
//   areas: capacity acap (or null) areas of the seed-seed faces; *nareas = number of faces
// returns 0 on success
static int eval_impl(Engine *e, int n, const double *P, const int *S, const double *w, double Aref, int nthreads, double *grad, double *info,
                     double *cell, double *areas, int acap, int *nareas) {
    if (!e || n < 2) return 1;
    const int K = e->K; const double lam = w[0], mu = w[1], nu = w[2], tau = w[3];
    std::vector<CellData> cells(n);
    auto T0 = std::chrono::steady_clock::now(); auto T1 = T0;
    std::string failure; std::atomic<bool> stop(false);
    int nt = 1;
#ifdef _OPENMP
    nt = nthreads > 0 ? nthreads : omp_get_max_threads();
#endif
    try {
        voro::pre_container pcon(0, g_box.x, 0, g_box.y, 0, g_box.z, false, false, false);
        for (int i = 0; i < n; ++i) pcon.put(i, P[3 * i], P[3 * i + 1], P[3 * i + 2]);
        int nx, ny, nz; pcon.guess_optimal(nx, ny, nz);
        voro::container con(0, g_box.x, 0, g_box.y, 0, g_box.z, nx, ny, nz, false, false, false, 8);
        pcon.setup(con);
        struct Task { int ijk, q, i, j, k, pid; };
        std::vector<Task> tasks; tasks.reserve(n);
        { voro::c_loop_all cl(con); if (cl.start()) do { tasks.push_back({cl.ijk, cl.q, cl.i, cl.j, cl.k, cl.pid()}); } while (cl.inc()); }
        const int64_t nt_ = (int64_t)tasks.size();
        if (nt_ != n) throw std::runtime_error("Voro++ lost seeds (coincident or outside the box)");

        // ---------------- pass 1: cells, E_CVT, wrong volume
#pragma omp parallel num_threads(nt)
        {
            voro::voro_compute<voro::container> vc(con, nx, ny, nz);
            voro::voronoicell_neighbor c;
            std::vector<double> vv; std::vector<int> fv, nbv;
#pragma omp for schedule(dynamic, 16)
            for (int64_t t = 0; t < nt_; ++t) {
                if (stop.load()) continue;
                try {
                    const Task &T = tasks[t]; int i = T.pid; CellData &cd = cells[i];
                    if (!vc.compute_cell(c, T.ijk, T.q, T.i, T.j, T.k)) throw std::runtime_error("cell computation failed");
                    V3 xi(P[3 * i], P[3 * i + 1], P[3 * i + 2]);
                    c.vertices(xi.x, xi.y, xi.z, vv); c.face_vertices(fv); c.neighbors(nbv);
                    int nv = (int)vv.size() / 3; cd.v.resize(nv); for (int a = 0; a < nv; ++a) cd.v[a] = V3(vv[3 * a], vv[3 * a + 1], vv[3 * a + 2]);
                    cd.faces.clear(); cd.nb = nbv; cd.vfaces.assign(nv, std::vector<int>());
                    for (size_t p = 0; p < fv.size();) { int m = fv[p]; std::vector<int> f(fv.begin() + p + 1, fv.begin() + p + 1 + m); p += m + 1;
                        for (int a : f) cd.vfaces[a].push_back((int)cd.faces.size()); cd.faces.push_back(f); }
                    // volume, centroid and E_CVT from tetrahedra with apex at the seed (signed, orientation fixed by the total)
                    double vtot = 0; V3 csum; double esum = 0;
                    for (auto &f : cd.faces) for (size_t k = 1; k + 1 < f.size(); ++k) {
                        V3 a = cd.v[f[0]] - xi, b = cd.v[f[k]] - xi, cc = cd.v[f[k + 1]] - xi;
                        double vt = dot(a, cross(b, cc)) / 6.0;
                        vtot += vt; csum += (vt / 4.0) * (a + b + cc);
                        esum += vt / 10.0 * (dot(a, a) + dot(b, b) + dot(cc, cc) + dot(a, b) + dot(a, cc) + dot(b, cc));
                    }
                    double sg = vtot >= 0 ? 1.0 : -1.0; cd.vol = sg * vtot; cd.cen = xi + (1.0 / cd.vol) * (sg * csum); cd.ecvt = sg * esum;
                    // aspect ratio from the vertex covariance
                    { V3 mean; for (auto &p : cd.v) mean += p; mean = (1.0 / nv) * mean; double C[3][3] = {{0}};
                      for (auto &p : cd.v) { V3 d = p - mean; double dd[3] = {d.x, d.y, d.z}; for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) C[a][b] += dd[a] * dd[b]; }
                      for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) C[a][b] /= (nv - 1.0);
                      double ev[3]; sym_eigs(C, ev); cd.asp = std::sqrt(std::max(ev[2], 1e-30) / std::max(ev[0], 1e-30)); }
                    // wrong volume
                    cd.wv = 0.0;
                    std::vector<int> fl; std::vector<int> sv(K);
                    { std::vector<char> bad(K, 0); std::vector<char> far(K, 0); double seedraw[16], raw[16];
                      double R2 = 0; for (auto &p : cd.v) R2 = std::max(R2, dot(p - xi, p - xi)); double R = std::sqrt(R2);
                      for (int k = 0; k < K; ++k) {                       // surfaces farther from the seed than the whole cell: one side for all vertices
                          const Surface &sf = e->surf[k]; double d2; int ii = sf.tree.nearest(xi, &d2);
                          seedraw[k] = dot(xi - sf.P(ii), sf.N(ii)) >= 0.0 ? 1.0 : -1.0; far[k] = std::sqrt(d2) > R + 3.0 * sf.spacing; }
                      for (auto &p : cd.v) {
                          for (int k = 0; k < K; ++k) raw[k] = far[k] ? seedraw[k] : e->surf[k].side(p);
                          for (int k = 0; k < K; ++k) { const Surface &sf = e->surf[k];
                              int lab = (sf.vref >= 0 && raw[sf.vref] * sf.vsign <= 0.0) ? 0 : (int)raw[k];
                              if (S[i * K + k] != 0 && lab != S[i * K + k]) bad[k] = 1; }
                          bool all = true; for (int k = 0; k < K; ++k) all = all && bad[k]; if (all) break; }
                      for (int k = 0; k < K; ++k) if (bad[k]) fl.push_back(k); }
                    if (!fl.empty()) {
                        std::vector<V3> Cc, Nn; std::vector<double> Ss;
                        for (int k : fl) { V3 q, nn; e->surf[k].plane_gauss(xi, q, nn); Cc.push_back(q); Nn.push_back(nn); Ss.push_back((double)S[i * K + k]); }
                        Polyhedron poly; for (auto &f : cd.faces) { Poly pf; for (int a : f) pf.push_back(cd.v[a]); poly.push_back(pf); }
                        cd.wv = wrong_multi(poly, polyhedron_volume(poly), Cc, Nn, Ss);
                    }
                    cd.ok = true;
                } catch (const std::exception &ex) {
#pragma omp critical(ce_fail)
                    { if (failure.empty()) failure = ex.what(); }
                    stop.store(true);
                }
            }
        }
        if (stop.load()) throw std::runtime_error(failure.empty() ? "cell computation failed" : failure);
    } catch (const std::exception &ex) { g_last_error = ex.what(); return 2; }

    T1 = std::chrono::steady_clock::now();
    // ---------------- faces between seeds: count, volume-uniformity weights
    int64_t nf = 0;
    std::vector<int> nfc(n, 0);
    for (int i = 0; i < n; ++i) for (size_t f = 0; f < cells[i].faces.size(); ++f) if (cells[i].nb[f] > i) { ++nf; ++nfc[i]; ++nfc[cells[i].nb[f]]; }
    const double mbar = 1.0 / n;
    std::vector<double> wvol(n);
    double Ecvt = 0, Vcut = 0, Pvol = 0;
    for (int i = 0; i < n; ++i) { Ecvt += cells[i].ecvt; Vcut += cells[i].wv; double r = cells[i].vol / mbar - 1.0; Pvol += r * r; wvol[i] = 2.0 * r / mbar / n; }
    Pvol /= n;
    const double fscale = mu / (double)std::max<int64_t>(nf, 1);

    // ---------------- pass 2: faces (P_face, P_vol gradient, cut gradient, chain rule to the seeds)
    std::vector<std::vector<double>> gt(nt, std::vector<double>(3 * (size_t)n, 0.0));
    std::vector<double> Pf_t(nt, 0.0);
    std::vector<std::vector<std::pair<int64_t, double>>> alist(nt);
    const bool want_grad = grad != nullptr;
#pragma omp parallel num_threads(nt)
    {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        double *g = gt[tid].data(); double Pf = 0;
#pragma omp for schedule(dynamic, 16)
        for (int i = 0; i < n; ++i) {
            const CellData &cd = cells[i];
            for (size_t fi = 0; fi < cd.faces.size(); ++fi) {
                int j = cd.nb[fi]; if (j <= i) continue;                      // seed-seed faces once (walls have j<0)
                const std::vector<int> &fvx = cd.faces[fi]; int m = (int)fvx.size(); if (m < 3) continue;
                Poly F(m); for (int a = 0; a < m; ++a) F[a] = cd.v[fvx[a]];
                V3 Ssum; for (int a = 0; a < m; ++a) Ssum += cross(F[a], F[(a + 1) % m]);
                double A = 0.5 * norm(Ssum); V3 nh = (1.0 / (2.0 * A + 1e-300)) * Ssum;
                alist[tid].push_back({(int64_t)i * 4096 + (int64_t)fi, A});
                V3 xa(P[3 * i], P[3 * i + 1], P[3 * i + 2]), xb(P[3 * j], P[3 * j + 1], P[3 * j + 2]); double d = norm(xb - xa);
                double s = tau * Aref - A;
                if (s > 0.0) Pf += (s / Aref) * (s / Aref);
                if (!want_grad) continue;
                double Af; V3 Mf; poly_moment(F, Af, Mf);
                // P_vol: shape derivative of the face
                { V3 ga = (nu * (wvol[i] - wvol[j]) / d) * (Mf - Af * xa), gb = (nu * (wvol[j] - wvol[i]) / d) * (Mf - Af * xb);
                  g[3 * i] += ga.x; g[3 * i + 1] += ga.y; g[3 * i + 2] += ga.z; g[3 * j] += gb.x; g[3 * j + 1] += gb.y; g[3 * j + 2] += gb.z; }
                // P_face: dA/d(vertex) and chain rule vertex -> generating seeds
                if (s > 0.0) {
                    double dPdA = -2.0 * s / (Aref * Aref) * fscale;
                    for (int a = 0; a < m; ++a) {
                        V3 dAdv = 0.5 * cross(F[(a + 1) % m] - F[(a + m - 1) % m], nh);
                        vertex_to_seeds(cd, i, fvx[a], dPdA * dAdv, P, g);
                    }
                }
                // V_cut: faces separating seeds of different labels move the interface volume
                std::vector<int> ks;
                for (int k = 0; k < K; ++k) { int sa = S[i * K + k], sb = S[j * K + k]; if (sa != sb && sa != 0 && sb != 0) ks.push_back(k); }
                if (!ks.empty()) {
                    V3 fc; for (auto &p : F) fc += p; fc = (1.0 / m) * fc;
                    std::vector<V3> Cc, Nn; std::vector<double> Sa, Sb;
                    for (int k : ks) { V3 q, nn; e->surf[k].plane_gauss(fc, q, nn); Cc.push_back(q); Nn.push_back(nn); Sa.push_back(S[i * K + k]); Sb.push_back(S[j * K + k]); }
                    double Aa, Ab; V3 Ma, Mb; poly_moment(clip_poly(F, Cc, Nn, Sa), Aa, Ma); poly_moment(clip_poly(F, Cc, Nn, Sb), Ab, Mb);
                    V3 ga = (lam / d) * ((Mb - Ab * xa) - (Ma - Aa * xa)), gb = (-lam / d) * ((Mb - Ab * xb) - (Ma - Aa * xb));
                    g[3 * i] += ga.x; g[3 * i + 1] += ga.y; g[3 * i + 2] += ga.z; g[3 * j] += gb.x; g[3 * j + 1] += gb.y; g[3 * j + 2] += gb.z;
                }
            }
        }
        Pf_t[tid] = Pf;
    }
    double Pf = 0; for (int t = 0; t < nt; ++t) Pf += Pf_t[t];
    Pf /= (double)std::max<int64_t>(nf, 1);
    if (want_grad) {
        for (int i = 0; i < n; ++i) {
            V3 gi(2.0 * cells[i].vol * (P[3 * i] - cells[i].cen.x), 2.0 * cells[i].vol * (P[3 * i + 1] - cells[i].cen.y), 2.0 * cells[i].vol * (P[3 * i + 2] - cells[i].cen.z));
            double sx = 0, sy = 0, sz = 0; for (int t = 0; t < nt; ++t) { sx += gt[t][3 * i]; sy += gt[t][3 * i + 1]; sz += gt[t][3 * i + 2]; }
            grad[3 * i] = gi.x + sx; grad[3 * i + 1] = gi.y + sy; grad[3 * i + 2] = gi.z + sz;
        }
    }
    if (info) { info[0] = Ecvt + lam * Vcut + mu * Pf + nu * Pvol; info[1] = Ecvt; info[2] = Vcut; info[3] = Pf; info[4] = Pvol; info[5] = (double)nf; info[6] = std::chrono::duration<double>(T1 - T0).count(); info[7] = std::chrono::duration<double>(std::chrono::steady_clock::now() - T1).count(); }
    if (cell) for (int i = 0; i < n; ++i) { cell[5 * i] = cells[i].vol; cell[5 * i + 1] = cells[i].wv; cell[5 * i + 2] = cells[i].asp; cell[5 * i + 3] = nfc[i]; cell[5 * i + 4] = 0; }
    if (areas) {
        std::vector<std::pair<int64_t, double>> all; for (int t = 0; t < nt; ++t) all.insert(all.end(), alist[t].begin(), alist[t].end());
        std::sort(all.begin(), all.end()); int c = (int)std::min<size_t>(all.size(), (size_t)acap);
        for (int t = 0; t < c; ++t) areas[t] = all[t].second;
        if (nareas) *nareas = (int)all.size();
    } else if (nareas) *nareas = (int)nf;
    return 0;
}

CE_API int ce_eval(void *h, int n, const double *P, const int *S, const double *w, double Aref, int nthreads, double *grad, double *info,
                   double *cell, double *areas, int acap, int *nareas) {
    return eval_impl(static_cast<Engine *>(h), n, P, S, w, Aref, nthreads, grad, info, cell, areas, acap, nareas);
}

// Monte-Carlo wrong-region fraction of the box: nearest seed label vs the true label of the point
CE_API double ce_mc_cut(void *h, int n, const double *P, const int *S, int64_t M, uint64_t seed, int nthreads) {
    Engine *e = static_cast<Engine *>(h); if (!e) return -1.0;
    KD tree; std::vector<double> Pc(P, P + 3 * (size_t)n); tree.build(Pc.data(), n);
    const int K = e->K; int64_t bad = 0;
    int nt = 1;
#ifdef _OPENMP
    nt = nthreads > 0 ? nthreads : omp_get_max_threads();
#endif
#pragma omp parallel num_threads(nt) reduction(+ : bad)
    {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        std::mt19937_64 rng(seed + 7919ull * (uint64_t)(tid + 1)); std::uniform_real_distribution<double> U(0.0, 1.0);
        int lab[16];
#pragma omp for schedule(static)
        for (int64_t t = 0; t < M; ++t) {
            V3 x(U(rng) * g_box.x, U(rng) * g_box.y, U(rng) * g_box.z); int i = tree.nearest(x); sides_at(*e, x, lab);
            for (int k = 0; k < K; ++k) if (lab[k] != S[i * K + k]) { ++bad; break; }
        }
    }
    return (double)bad / (double)M;
}

// ====================================================================================================== PLY input and surface sampling
#include <cstdio>
#include <fstream>
#include <functional>
#include <sstream>
namespace {

struct Mesh { std::vector<double> V; std::vector<int> F; };
enum PT { T_I8, T_U8, T_I16, T_U16, T_I32, T_U32, T_F32, T_F64, T_BAD };
PT ptype(const std::string &t) {
    if (t == "char" || t == "int8") return T_I8;      if (t == "uchar" || t == "uint8") return T_U8;
    if (t == "short" || t == "int16") return T_I16;   if (t == "ushort" || t == "uint16") return T_U16;
    if (t == "int" || t == "int32") return T_I32;     if (t == "uint" || t == "uint32") return T_U32;
    if (t == "float" || t == "float32") return T_F32; if (t == "double" || t == "float64") return T_F64;
    return T_BAD;
}
int psize(PT t) { switch (t) { case T_I8: case T_U8: return 1; case T_I16: case T_U16: return 2; case T_I32: case T_U32: case T_F32: return 4; case T_F64: return 8; default: return 0; } }

// reads a PLY file (ascii, binary little/big endian); polygons are fan-triangulated; other elements are skipped
Mesh read_ply(const std::string &path) {
    std::ifstream f(path.c_str(), std::ios::binary); if (!f) throw std::runtime_error("cannot open " + path);
    std::string data((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    size_t he = data.find("end_header"); if (he == std::string::npos) throw std::runtime_error("not a PLY file: " + path);
    size_t hend = data.find('\n', he); if (hend == std::string::npos) throw std::runtime_error("bad PLY header"); ++hend;
    struct Prop { std::string name; PT t = T_BAD; bool list = false; PT ct = T_BAD; };
    struct Elem { std::string name; int64_t n = 0; std::vector<Prop> props; };
    std::vector<Elem> el; std::string fmt; std::istringstream hs(data.substr(0, hend)); std::string line;
    while (std::getline(hs, line)) {
        std::istringstream ls(line); std::string w; ls >> w;
        if (w == "format") ls >> fmt;
        else if (w == "element") { Elem e; ls >> e.name >> e.n; el.push_back(e); }
        else if (w == "property" && !el.empty()) {
            Prop p; std::string t; ls >> t;
            if (t == "list") { std::string ct, it; ls >> ct >> it >> p.name; p.list = true; p.ct = ptype(ct); p.t = ptype(it); }
            else { p.t = ptype(t); ls >> p.name; }
            el.back().props.push_back(p);
        }
    }
    const bool ascii = fmt == "ascii", be = fmt == "binary_big_endian";
    if (!ascii && fmt != "binary_little_endian" && !be) throw std::runtime_error("unsupported PLY format");
    const unsigned char *bp = (const unsigned char *)data.data() + hend, *bend = (const unsigned char *)data.data() + data.size();
    const char *ap = data.c_str() + hend;
    auto next = [&](PT t) -> double {
        if (ascii) { char *e2; double v = std::strtod(ap, &e2); if (e2 == ap) throw std::runtime_error("PLY: unexpected end of data"); ap = e2; return v; }
        int sz = psize(t); if (sz == 0 || bp + sz > bend) throw std::runtime_error("PLY: unexpected end of data");
        unsigned char b[8]; for (int i = 0; i < sz; ++i) b[i] = be ? bp[sz - 1 - i] : bp[i]; bp += sz;
        switch (t) {
            case T_I8: return (double)*(const int8_t *)b;   case T_U8: return (double)b[0];
            case T_I16: { int16_t v; std::memcpy(&v, b, 2); return v; } case T_U16: { uint16_t v; std::memcpy(&v, b, 2); return v; }
            case T_I32: { int32_t v; std::memcpy(&v, b, 4); return v; } case T_U32: { uint32_t v; std::memcpy(&v, b, 4); return v; }
            case T_F32: { float v; std::memcpy(&v, b, 4); return v; }   default: { double v; std::memcpy(&v, b, 8); return v; }
        }
    };
    Mesh m; int64_t nv = 0;
    for (const Elem &e : el) {
        if (e.name == "vertex") {
            int ix = -1, iy = -1, iz = -1; for (size_t p = 0; p < e.props.size(); ++p) { if (e.props[p].name == "x") ix = (int)p; if (e.props[p].name == "y") iy = (int)p; if (e.props[p].name == "z") iz = (int)p; }
            if (ix < 0 || iy < 0 || iz < 0) throw std::runtime_error("PLY: vertex without x,y,z");
            nv = e.n; m.V.resize(3 * (size_t)e.n);
            for (int64_t r = 0; r < e.n; ++r) for (size_t p = 0; p < e.props.size(); ++p) {
                const Prop &pr = e.props[p];
                if (pr.list) { int c = (int)next(pr.ct); for (int q = 0; q < c; ++q) next(pr.t); continue; }
                double v = next(pr.t); if ((int)p == ix) m.V[3 * r] = v; else if ((int)p == iy) m.V[3 * r + 1] = v; else if ((int)p == iz) m.V[3 * r + 2] = v;
            }
        } else {
            for (int64_t r = 0; r < e.n; ++r) for (const Prop &pr : e.props) {
                if (!pr.list) { next(pr.t); continue; }
                int c = (int)next(pr.ct); std::vector<int> idx(c);
                for (int q = 0; q < c; ++q) idx[q] = (int)next(pr.t);
                if (e.name == "face" && (pr.name == "vertex_indices" || pr.name == "vertex_index"))
                    for (int q = 1; q + 1 < c; ++q) { m.F.push_back(idx[0]); m.F.push_back(idx[q]); m.F.push_back(idx[q + 1]); }
            }
        }
    }
    if (nv == 0 || m.F.empty()) throw std::runtime_error("PLY without vertices or faces");
    for (int v : m.F) if (v < 0 || v >= nv) throw std::runtime_error("PLY: face index out of range");
    return m;
}

// area-uniform samples with interpolated unit normals (smooth) + total area
void sample_mesh(const Mesh &m, int64_t M, uint64_t seed, std::vector<double> &pts, std::vector<double> &nr, double &area) {
    size_t nv = m.V.size() / 3, nf = m.F.size() / 3; std::vector<V3> vn(nv); std::vector<double> cum(nf);
    double tot = 0;
    for (size_t f = 0; f < nf; ++f) {
        V3 a(m.V[3 * m.F[3 * f]], m.V[3 * m.F[3 * f] + 1], m.V[3 * m.F[3 * f] + 2]), b(m.V[3 * m.F[3 * f + 1]], m.V[3 * m.F[3 * f + 1] + 1], m.V[3 * m.F[3 * f + 1] + 2]);
        V3 c(m.V[3 * m.F[3 * f + 2]], m.V[3 * m.F[3 * f + 2] + 1], m.V[3 * m.F[3 * f + 2] + 2]);
        V3 fn = cross(b - a, c - a); for (int k = 0; k < 3; ++k) vn[m.F[3 * f + k]] += fn; tot += 0.5 * norm(fn); cum[f] = tot;
    }
    for (V3 &v : vn) { double l = norm(v); if (l > 1e-300) v = (1.0 / l) * v; }
    std::mt19937_64 rng(seed); std::uniform_real_distribution<double> U(0.0, 1.0);
    pts.resize(3 * (size_t)M); nr.resize(3 * (size_t)M);
    for (int64_t t = 0; t < M; ++t) {
        double r = U(rng) * tot; size_t f = std::lower_bound(cum.begin(), cum.end(), r) - cum.begin(); if (f >= nf) f = nf - 1;
        double u = U(rng), v = U(rng); if (u + v > 1.0) { u = 1.0 - u; v = 1.0 - v; }
        double w0 = 1.0 - u - v; int i0 = m.F[3 * f], i1 = m.F[3 * f + 1], i2 = m.F[3 * f + 2];
        V3 p0(m.V[3 * i0], m.V[3 * i0 + 1], m.V[3 * i0 + 2]), p1(m.V[3 * i1], m.V[3 * i1 + 1], m.V[3 * i1 + 2]), p2(m.V[3 * i2], m.V[3 * i2 + 1], m.V[3 * i2 + 2]);
        V3 p = w0 * p0 + u * p1 + v * p2, n = w0 * vn[i0] + u * vn[i1] + v * vn[i2]; double l = norm(n); n = (1.0 / std::max(l, 1e-300)) * n;
        pts[3 * t] = p.x; pts[3 * t + 1] = p.y; pts[3 * t + 2] = p.z; nr[3 * t] = n.x; nr[3 * t + 1] = n.y; nr[3 * t + 2] = n.z;
    }
    area = tot;
}

}  // namespace

CE_API int ce_load_surface_ply(void *h, int k, const char *path, int64_t M, double sigma, int vref, int vsign, uint64_t seed, double *area_out) {
    Engine *e = static_cast<Engine *>(h); if (!e) return 1;
    try {
        Mesh m = read_ply(path); std::vector<double> pts, nr; double area = 0; sample_mesh(m, M, seed + 101ull * (uint64_t)(k + 1), pts, nr, area);
        if (area_out) *area_out = area;
        return install_surface(e, k, M, pts.data(), nr.data(), sigma, vref, vsign, area);
    } catch (const std::exception &) { return 3; }
}
CE_API int ce_set_box(void *h, double bx, double by, double bz) {       // box [0,bx]x[0,by]x[0,bz]; surfaces and seeds must use the same normalised coordinates
    if (!h || !(bx > 0) || !(by > 0) || !(bz > 0)) return 1; g_box = V3(bx, by, bz); return 0;
}
CE_API int ce_load_surface_mesh(void *h, int k, int64_t nv, const double *V, int64_t nt, const int *T, int64_t M, double sigma, int vref, int vsign, uint64_t seed, double *area_out) {
    Engine *e = static_cast<Engine *>(h); if (!e || nv < 3 || nt < 1) return 1;
    try {
        Mesh m; m.V.assign(V, V + 3 * (size_t)nv); m.F.assign(T, T + 3 * (size_t)nt);
        for (int v : m.F) if (v < 0 || v >= nv) return 3;
        std::vector<double> pts, nr; double area = 0; sample_mesh(m, M, seed + 101ull * (uint64_t)(k + 1), pts, nr, area);
        if (area_out) *area_out = area;
        return install_surface(e, k, M, pts.data(), nr.data(), sigma, vref, vsign, area);
    } catch (const std::exception &) { return 3; }
}
CE_API void ce_set_sigma(void *h, int k, double sigma) { Engine *e = static_cast<Engine *>(h); if (e && k >= 0 && k < e->K) e->surf[k].sigma = sigma; }

// ====================================================================================================== seed generation, Lloyd, L-BFGS
namespace {

const double CLAMP_EPS = 1e-3;
inline V3 clampbox(const V3 &p) { return V3(std::min(std::max(p.x, CLAMP_EPS), g_box.x - CLAMP_EPS), std::min(std::max(p.y, CLAMP_EPS), g_box.y - CLAMP_EPS), std::min(std::max(p.z, CLAMP_EPS), g_box.z - CLAMP_EPS)); }

inline bool valid_at(const Engine &E, int k, const V3 &x) { const Surface &s = E.surf[k]; return s.vref < 0 || E.surf[s.vref].side(x) * s.vsign > 0.0; }

// move seeds away from the surfaces they must stay on one side of (distance >= rho along the sample normal)
void push_out(const Engine &E, std::vector<V3> &P, double rho, const std::vector<int> *S, int n_pass = 6) {
    const int K = E.K; const size_t n = P.size(); std::vector<int> Sc(n * K);
    for (int pass = 0; pass < n_pass; ++pass) {
        if (S) std::copy(S->begin(), S->end(), Sc.begin()); else for (size_t i = 0; i < n; ++i) sides_at(E, P[i], &Sc[i * K]);
        for (int k = 0; k < K; ++k) {
            const Surface &sf = E.surf[k];
#pragma omp parallel for schedule(static)
            for (int64_t i = 0; i < (int64_t)n; ++i) {
                int sg = Sc[i * K + k]; if (sg == 0) continue; int ii; double d = sf.sdist(P[i], ii);
                double m = std::max(0.0, rho - sg * d); if (m > 0.0) P[i] += (m * sg) * sf.N(ii);
            }
        }
    }
}

// blue-noise points on a (candidate) point cloud: discrete Lloyd on the samples
void blue_noise(const std::vector<V3> &cand, int npt, std::mt19937_64 &rng, int n_iter, std::vector<int> &out) {
    int nc = (int)cand.size(); out.clear(); if (nc == 0 || npt < 1) return; npt = std::min(npt, nc);
    std::vector<double> cflat(3 * (size_t)nc); for (int i = 0; i < nc; ++i) { cflat[3 * i] = cand[i].x; cflat[3 * i + 1] = cand[i].y; cflat[3 * i + 2] = cand[i].z; }
    KD tc; tc.build(cflat.data(), nc);
    std::vector<int> perm(nc); for (int i = 0; i < nc; ++i) perm[i] = i; std::shuffle(perm.begin(), perm.end(), rng);
    int nu = std::min(nc, 60000); std::vector<V3> U(nu); for (int i = 0; i < nu; ++i) U[i] = cand[perm[i]];
    std::shuffle(perm.begin(), perm.end(), rng); std::vector<V3> g(npt); for (int i = 0; i < npt; ++i) g[i] = cand[perm[i]];
    std::vector<double> gflat(3 * (size_t)npt);
    for (int it = 0; it < n_iter; ++it) {
        for (int i = 0; i < npt; ++i) { gflat[3 * i] = g[i].x; gflat[3 * i + 1] = g[i].y; gflat[3 * i + 2] = g[i].z; }
        KD tg; tg.build(gflat.data(), npt);
        std::vector<V3> acc(npt); std::vector<int> cnt(npt, 0);
        for (int u = 0; u < nu; ++u) { int l = tg.nearest(U[u]); acc[l] += U[u]; ++cnt[l]; }
        for (int i = 0; i < npt; ++i) if (cnt[i] > 0) { V3 c = (1.0 / cnt[i]) * acc[i]; g[i] = cand[tc.nearest(c)]; }
    }
    out.resize(npt); for (int i = 0; i < npt; ++i) out[i] = tc.nearest(g[i]);
}

// Voronoi cell centroids and volumes (Lloyd step)
void voro_centroids(const std::vector<V3> &P, int nt, std::vector<V3> &cen) {
    int n = (int)P.size(); cen.assign(n, V3());
    voro::pre_container pcon(0, g_box.x, 0, g_box.y, 0, g_box.z, false, false, false);
    for (int i = 0; i < n; ++i) pcon.put(i, P[i].x, P[i].y, P[i].z);
    int nx, ny, nz; pcon.guess_optimal(nx, ny, nz);
    voro::container con(0, g_box.x, 0, g_box.y, 0, g_box.z, nx, ny, nz, false, false, false, 8); pcon.setup(con);
    struct Task { int ijk, q, i, j, k, pid; }; std::vector<Task> tasks;
    { voro::c_loop_all cl(con); if (cl.start()) do { tasks.push_back({cl.ijk, cl.q, cl.i, cl.j, cl.k, cl.pid()}); } while (cl.inc()); }
    if ((int)tasks.size() != n) throw std::runtime_error("Voro++ lost seeds");
    std::atomic<bool> fail(false);
#pragma omp parallel num_threads(nt)
    {
        voro::voro_compute<voro::container> vc(con, nx, ny, nz); voro::voronoicell c;
#pragma omp for schedule(dynamic, 32)
        for (int64_t t = 0; t < (int64_t)tasks.size(); ++t) {
            const Task &T = tasks[t];
            if (!vc.compute_cell(c, T.ijk, T.q, T.i, T.j, T.k)) { fail.store(true); continue; }
            double cx, cy, cz; c.centroid(cx, cy, cz); cen[T.pid] = V3(P[T.pid].x + cx, P[T.pid].y + cy, P[T.pid].z + cz);
        }
    }
    if (fail.load()) throw std::runtime_error("cell computation failed");
}

typedef std::function<double(const std::vector<double> &, std::vector<double> &)> ObjFun;

struct LbfgsOut { int nit = 0, nfev = 0; double f = 0; std::string msg; };

// bound-constrained L-BFGS (projected: active variables are frozen, Armijo backtracking along the projected path)
LbfgsOut lbfgs_b(const ObjFun &fun, std::vector<double> &x, const std::vector<double> &lo, const std::vector<double> &hi, int maxit, int mem,
                 double ftol, const std::function<bool(int, double)> &cb) {
    const size_t m = x.size(); LbfgsOut out; std::vector<double> g(m), gn(m), xn(m), d(m), q(m);
    for (size_t i = 0; i < m; ++i) x[i] = std::min(std::max(x[i], lo[i]), hi[i]);
    double f = fun(x, g); ++out.nfev;
    std::vector<std::vector<double>> S, Y; std::vector<double> rho; int small = 0;
    for (int it = 0; it < maxit; ++it) {
        std::vector<char> act(m, 0); double gmax = 0;
        for (size_t i = 0; i < m; ++i) { act[i] = ((x[i] <= lo[i] + 1e-14 && g[i] > 0) || (x[i] >= hi[i] - 1e-14 && g[i] < 0)); q[i] = act[i] ? 0.0 : g[i]; gmax = std::max(gmax, std::fabs(q[i])); }
        if (gmax < 1e-12) { out.msg = "projected gradient small"; break; }
        // two-loop recursion
        d = q; std::vector<double> al(S.size());
        for (int j = (int)S.size() - 1; j >= 0; --j) { double a = 0; for (size_t i = 0; i < m; ++i) a += S[j][i] * d[i]; a *= rho[j]; al[j] = a; for (size_t i = 0; i < m; ++i) d[i] -= a * Y[j][i]; }
        double gam = 1.0;
        if (!S.empty()) { double sy = 0, yy = 0; size_t l = S.size() - 1; for (size_t i = 0; i < m; ++i) { sy += S[l][i] * Y[l][i]; yy += Y[l][i] * Y[l][i]; } gam = sy / std::max(yy, 1e-300); }
        for (size_t i = 0; i < m; ++i) d[i] *= gam;
        for (size_t j = 0; j < S.size(); ++j) { double b = 0; for (size_t i = 0; i < m; ++i) b += Y[j][i] * d[i]; b *= rho[j]; for (size_t i = 0; i < m; ++i) d[i] += S[j][i] * (al[j] - b); }
        for (size_t i = 0; i < m; ++i) d[i] = act[i] ? 0.0 : -d[i];
        double dg = 0; for (size_t i = 0; i < m; ++i) dg += d[i] * q[i];
        if (dg >= 0) { S.clear(); Y.clear(); rho.clear(); for (size_t i = 0; i < m; ++i) d[i] = -q[i]; dg = 0; for (size_t i = 0; i < m; ++i) dg += d[i] * q[i]; }
        double alpha = S.empty() ? std::min(1.0, 0.1 / std::sqrt(std::max(-dg, 1e-300))) : 1.0, fn = f; bool ok = false;
        for (int ls = 0; ls < 22; ++ls) {
            for (size_t i = 0; i < m; ++i) xn[i] = std::min(std::max(x[i] + alpha * d[i], lo[i]), hi[i]);
            try { fn = fun(xn, gn); } catch (const std::exception &) { fn = 1e300; }       // a failed evaluation (degenerate geometry) just rejects the step
            ++out.nfev; double dec = 0; for (size_t i = 0; i < m; ++i) dec += g[i] * (xn[i] - x[i]);
            if (fn <= f + 1e-4 * dec && std::isfinite(fn)) { ok = true; break; }
            alpha *= 0.5;
        }
        if (!ok) { if (std::getenv("CE_VERBOSE")) std::fprintf(stderr, "line search failed at it %d (hist %d)\n", it, (int)S.size()); if (!S.empty()) { S.clear(); Y.clear(); rho.clear(); continue; } out.msg = "line search failed"; break; }
        std::vector<double> s(m), y(m); double sy = 0, ss = 0, yy = 0;
        for (size_t i = 0; i < m; ++i) { s[i] = xn[i] - x[i]; y[i] = gn[i] - g[i]; sy += s[i] * y[i]; ss += s[i] * s[i]; yy += y[i] * y[i]; }
        if (sy > 1e-10 * std::sqrt(ss * yy)) { if ((int)S.size() == mem) { S.erase(S.begin()); Y.erase(Y.begin()); rho.erase(rho.begin()); } S.push_back(s); Y.push_back(y); rho.push_back(1.0 / sy); }
        double df = f - fn; x = xn; g = gn; f = fn; out.nit = it + 1;
        if (std::getenv("CE_VERBOSE")) std::fprintf(stderr, "it %d f %.10e alpha %.3e nfev %d |q|max %.3e hist %d\n", out.nit, f, alpha, out.nfev, gmax, (int)S.size());
        if (cb && !cb(out.nit, f)) { out.msg = "cancelled"; break; }
        if (df <= ftol * std::max(1.0, std::fabs(f))) { if (++small >= 3) { out.msg = "converged (ftol)"; break; } } else small = 0;
        if (it + 1 == maxit) out.msg = "max iterations";
    }
    out.f = f; return out;
}

}  // namespace

typedef int (*ce_progress_cb)(double frac, const char *stage);

// Full pipeline: seeds on the surfaces (frozen pairs), free seeds + Lloyd, then L-BFGS on the energy.
//  par: [0] N total seeds  [1] SF pair spacing / h  [2] AF pair offset / spacing  [3] RF forbidden band / h  [4] BF keep-out from other surfaces / h
//       [5] Lloyd iterations  [6] lam  [7] mu (x E_CVT0)  [8] nu (x E_CVT0)  [9] tau  [10] max L-BFGS iterations  [11] RNG seed  [12] threads
//       [13] sigma factor (plane smoothing = factor*h; default 0.6)
//  out: P (N*3), S (N*K labels), fixed (N); info[64]: see below.  returns 0 on success, 1 bad args, 2 failure, 4 cancelled
// seeds that collapse (almost) onto the same point (several seeds pushed to a wall corner or to the junction of surfaces) make Voro++ fail:
// separate those closer than eps; the frozen pair seeds (index < from) are never moved
static void spread_dups(std::vector<V3> &P, int from, double eps, std::mt19937_64 &rng) {
    std::uniform_real_distribution<double> U(-1.0, 1.0); const double b = 2.0 * eps;
    for (int pass = 0; pass < 20; ++pass) {
        std::unordered_map<long long, std::vector<int>> g; auto key = [&](long long a, long long bb, long long c) { return (a * 73856093LL) ^ (bb * 19349663LL) ^ (c * 83492791LL); };
        bool any = false;
        for (int i = 0; i < (int)P.size(); ++i) {
            long long a = (long long)std::floor(P[i].x / b), bb = (long long)std::floor(P[i].y / b), c = (long long)std::floor(P[i].z / b); int hit = -1;
            for (int da = -1; da <= 1 && hit < 0; ++da) for (int db = -1; db <= 1 && hit < 0; ++db) for (int dc = -1; dc <= 1 && hit < 0; ++dc) {
                auto it = g.find(key(a + da, bb + db, c + dc)); if (it == g.end()) continue;
                for (int q : it->second) if (norm(P[i] - P[q]) < eps) { hit = q; break; }
            }
            if (hit >= 0) {
                int m = (i >= from) ? i : hit; if (m >= from) { P[m] = clampbox(P[m] + (4.0 * eps) * V3(U(rng), U(rng), U(rng))); any = true; }
            }
            g[key(a, bb, c)].push_back(i);
        }
        if (!any) break;
    }
}

CE_API int ce_run(void *hnd, const double *par, double *Pout, int *Sout, int *fixedout, double *info, ce_progress_cb cb) {
    Engine *e = static_cast<Engine *>(hnd); if (!e) return 1;
    using clk = std::chrono::steady_clock; auto t0 = clk::now();
    auto prog = [&](double f, const char *st) -> bool { return !cb || cb(f, st) == 0; };
    try {
        const int N = (int)par[0], K = e->K; const double SF = par[1], AF = par[2], RF = par[3], BF = par[4]; const int nlloyd = (int)par[5];
        const double lam = par[6], mu = par[7], nu = par[8], tau = par[9]; const int maxit = (int)par[10]; const uint64_t seed = (uint64_t)par[11];
        int nt = 1;
#ifdef _OPENMP
        nt = par[12] > 0 ? (int)par[12] : omp_get_max_threads();
#endif
        const double hh = std::cbrt(1.0 / N), s = SF * hh, delta = AF * s, beta = BF * hh;
        { double sf = par[13] > 0 ? par[13] : 0.6; for (int k = 0; k < K; ++k) e->surf[k].sigma = sf * hh; }
        for (int k = 0; k < K; ++k) if (e->surf[k].pts.empty()) return 1;
        std::mt19937_64 rng(seed ? seed : 1ull);
        // --- frozen pairs on every surface
        std::vector<V3> pairs; std::vector<int> counts(K, 0);
        for (int k = 0; k < K; ++k) {
            const Surface &sf = e->surf[k]; const int ns = (int)(sf.pts.size() / 3); std::vector<V3> cand, cn;
            for (int i = 0; i < ns; ++i) {
                V3 p = sf.P(i), n = sf.N(i), pp = p + delta * n, pm = p - delta * n; bool ok = true;
                for (int a = 0; a < 3 && ok; ++a) ok = pp[a] > 2e-3 && pp[a] < g_box[a] - 2e-3 && pm[a] > 2e-3 && pm[a] < g_box[a] - 2e-3;
                if (!ok || !valid_at(*e, k, p)) continue;
                for (int j = 0; j < K && ok; ++j) if (j != k) { int ii; if (valid_at(*e, j, p) && std::fabs(e->surf[j].sdist(p, ii)) < beta) ok = false; }
                if (ok) { cand.push_back(p); cn.push_back(n); }
            }
            if (cand.empty()) continue;
            double area_in = sf.area * (double)cand.size() / ns; int npt = (int)std::lround(area_in / (0.5 * std::sqrt(3.0) * s * s)); std::vector<int> sel;
            blue_noise(cand, npt, rng, par[14] > 0 ? (int)par[14] : 60, sel);
            for (int i : sel) {
                V3 p = cand[i], n = cn[i]; bool ok = true;
                for (int j = 0; j < K && ok; ++j) if (j != k) { int ii; if (valid_at(*e, j, p) && std::fabs(e->surf[j].sdist(p, ii)) < 0.7 * beta) ok = false; }
                if (!ok) continue; pairs.push_back(p + delta * n); pairs.push_back(p - delta * n); ++counts[k];
            }
            if (!prog(0.05 * (k + 1) / K, "surface seeds")) return 4;
        }
        const int nF = (int)pairs.size(); if (nF >= N) return 1;
        // --- free seeds
        std::vector<V3> P(N); std::vector<int> S((size_t)N * K); std::vector<char> fixed(N, 0);
        std::uniform_real_distribution<double> U(0.0, 1.0);
        for (int i = 0; i < nF; ++i) { P[i] = pairs[i]; fixed[i] = 1; }
        std::vector<V3> fr(N - nF); for (auto &p : fr) p = V3(U(rng) * g_box.x, U(rng) * g_box.y, U(rng) * g_box.z);
        push_out(*e, fr, RF * hh, nullptr); for (auto &p : fr) p = clampbox(p);
        { std::vector<int> sf((size_t)fr.size() * K); for (size_t i = 0; i < fr.size(); ++i) sides_at(*e, fr[i], &sf[i * K]); push_out(*e, fr, RF * hh, &sf); }
        for (auto &p : fr) p = clampbox(p);
        for (int i = nF; i < N; ++i) P[i] = fr[i - nF];
        spread_dups(P, nF, 2e-3 * hh, rng);
        for (int i = 0; i < N; ++i) sides_at(*e, P[i], &S[(size_t)i * K]);
        // --- Lloyd on the free seeds
        for (int it = 0; it < nlloyd; ++it) {
            std::vector<V3> cen; voro_centroids(P, nt, cen);
            std::vector<V3> mv(N - nF); for (int i = nF; i < N; ++i) mv[i - nF] = cen[i];
            std::vector<int> sf((size_t)(N - nF) * K); for (int i = nF; i < N; ++i) for (int k = 0; k < K; ++k) sf[(size_t)(i - nF) * K + k] = S[(size_t)i * K + k];
            push_out(*e, mv, RF * hh, &sf); for (int i = nF; i < N; ++i) P[i] = clampbox(mv[i - nF]); spread_dups(P, nF, 2e-3 * hh, rng);
            if (!prog(0.05 + 0.15 * (it + 1.0) / std::max(nlloyd, 1), "Lloyd")) return 4;
        }
        auto t1 = clk::now();
        if (!prog(0.2, "reference energy")) return 4;
        // --- reference values and weights
        std::vector<double> Pf((size_t)N * 3); for (int i = 0; i < N; ++i) { Pf[3 * i] = P[i].x; Pf[3 * i + 1] = P[i].y; Pf[3 * i + 2] = P[i].z; }
        std::vector<double> areas(N * 20 + 1000); int na = 0; double inf[8], w4[4] = {0, 0, 0, tau};
        if (eval_impl(e, N, Pf.data(), S.data(), w4, 1.0, nt, nullptr, inf, nullptr, areas.data(), (int)areas.size(), &na)) return 2;
        areas.resize(std::min<size_t>(na, areas.size())); std::nth_element(areas.begin(), areas.begin() + areas.size() / 2, areas.end());
        const double Aref = areas[areas.size() / 2], E0 = inf[1]; double w[4] = {lam, mu * E0, nu * E0, tau};
        std::vector<double> c0(N * 5); double inf0[8]; std::vector<double> ar0(N * 20 + 1000); int na0 = 0;
        if (eval_impl(e, N, Pf.data(), S.data(), w, Aref, nt, nullptr, inf0, c0.data(), ar0.data(), (int)ar0.size(), &na0)) return 2;
        if (!prog(0.22, "initial conformity check")) return 4; info[32] = inf0[2]; info[33] = ce_mc_cut(e, N, Pf.data(), S.data(), 300000, 5, nt); auto t1b = clk::now();
        // --- L-BFGS over the free seeds
        std::vector<int> fidx; for (int i = 0; i < N; ++i) if (!fixed[i]) fidx.push_back(i);
        std::vector<double> x(3 * fidx.size()), lo(x.size(), CLAMP_EPS), hi(x.size(), 1 - CLAMP_EPS);
        for (size_t a = 0; a < hi.size(); ++a) hi[a] = g_box[(int)(a % 3)] - CLAMP_EPS;
        for (size_t a = 0; a < fidx.size(); ++a) { x[3 * a] = P[fidx[a]].x; x[3 * a + 1] = P[fidx[a]].y; x[3 * a + 2] = P[fidx[a]].z; }
        std::vector<double> gfull((size_t)N * 3);
        ObjFun fun = [&](const std::vector<double> &xx, std::vector<double> &gg) -> double {
            for (size_t a = 0; a < fidx.size(); ++a) { Pf[3 * fidx[a]] = xx[3 * a]; Pf[3 * fidx[a] + 1] = xx[3 * a + 1]; Pf[3 * fidx[a] + 2] = xx[3 * a + 2]; }
            double fi[8]; if (eval_impl(e, N, Pf.data(), S.data(), w, Aref, nt, gfull.data(), fi, nullptr, nullptr, 0, nullptr)) throw std::runtime_error("energy evaluation failed");
            for (size_t a = 0; a < fidx.size(); ++a) { gg[3 * a] = gfull[3 * fidx[a]]; gg[3 * a + 1] = gfull[3 * fidx[a] + 1]; gg[3 * a + 2] = gfull[3 * fidx[a] + 2]; }
            return fi[0];
        };
        bool cancelled = false;
        LbfgsOut lo_ = lbfgs_b(fun, x, lo, hi, maxit, 20, 1e-13, [&](int it, double f) {
            char buf[96]; std::snprintf(buf, sizeof buf, "L-BFGS iteration %d / %d  (E = %.5g)", it, maxit, f);
            if (!prog(0.2 + 0.7 * (double)it / std::max(maxit, 1), buf)) { cancelled = true; return false; } return true; });
        if (cancelled) return 4;
        for (size_t a = 0; a < fidx.size(); ++a) { Pf[3 * fidx[a]] = x[3 * a]; Pf[3 * fidx[a] + 1] = x[3 * a + 1]; Pf[3 * fidx[a] + 2] = x[3 * a + 2]; }
        auto t2 = clk::now(); if (!prog(0.92, "final quality metrics")) return 4;
        // --- final metrics
        std::vector<double> cf(N * 5); std::vector<double> arf(N * 20 + 1000); int naf = 0; double inff[8];
        if (eval_impl(e, N, Pf.data(), S.data(), w, Aref, nt, nullptr, inff, cf.data(), arf.data(), (int)arf.size(), &naf)) return 2;
        arf.resize(std::min<size_t>(naf, arf.size())); std::vector<double> sorted = arf; std::nth_element(sorted.begin(), sorted.begin() + sorted.size() / 2, sorted.end());
        double med = sorted[sorted.size() / 2]; int small = 0; for (double a : arf) if (a < 0.05 * med) ++small;
        double amax = 0, asum = 0, vs = 0, vs2 = 0; for (int i = 0; i < N; ++i) { amax = std::max(amax, cf[5 * i + 2]); asum += cf[5 * i + 2]; vs += cf[5 * i]; vs2 += cf[5 * i] * cf[5 * i]; }
        double vm = vs / N, vsd = std::sqrt(std::max(vs2 / N - vm * vm, 0.0));
        for (int i = 0; i < N; ++i) { Pout[3 * i] = Pf[3 * i]; Pout[3 * i + 1] = Pf[3 * i + 1]; Pout[3 * i + 2] = Pf[3 * i + 2]; fixedout[i] = fixed[i]; for (int k = 0; k < K; ++k) Sout[(size_t)i * K + k] = S[(size_t)i * K + k]; }
        info[0] = nF; info[1] = N - nF; info[2] = lo_.nfev; info[3] = lo_.nit; info[4] = inff[0]; info[5] = Aref; info[6] = E0; info[7] = inff[2];
        if (!prog(0.97, "Monte-Carlo conformity check")) return 4; info[8] = ce_mc_cut(e, N, Pf.data(), S.data(), 400000, 5, nt); info[9] = amax; info[10] = asum / N; info[11] = small; info[12] = (double)arf.size(); info[13] = vsd / vm;
        info[14] = std::chrono::duration<double>(t1 - t0).count(); info[15] = std::chrono::duration<double>(t2 - t1).count();
        for (int k = 0; k < K && 16 + k < 32; ++k) info[16 + k] = counts[k];
        info[34] = 0; info[35] = std::chrono::duration<double>(t1b - t1).count(); info[36] = std::chrono::duration<double>(clk::now() - t2).count();
        return 0;
    } catch (const std::exception &ex) { g_last_error = ex.what(); return 2; }
}

// ====================================================================================================== VTK export
#include <map>
#include <unordered_map>
namespace {
struct ExpCell { std::vector<V3> v; std::vector<std::vector<int>> faces; };

void extract_cells(const double *P, int n, int nt, std::vector<ExpCell> &out) {
    out.assign(n, ExpCell());
    voro::pre_container pcon(0, g_box.x, 0, g_box.y, 0, g_box.z, false, false, false);
    for (int i = 0; i < n; ++i) pcon.put(i, P[3 * i], P[3 * i + 1], P[3 * i + 2]);
    int nx, ny, nz; pcon.guess_optimal(nx, ny, nz);
    voro::container con(0, g_box.x, 0, g_box.y, 0, g_box.z, nx, ny, nz, false, false, false, 8); pcon.setup(con);
    struct Task { int ijk, q, i, j, k, pid; }; std::vector<Task> tasks;
    { voro::c_loop_all cl(con); if (cl.start()) do { tasks.push_back({cl.ijk, cl.q, cl.i, cl.j, cl.k, cl.pid()}); } while (cl.inc()); }
    if ((int)tasks.size() != n) throw std::runtime_error("Voro++ lost seeds");
    std::atomic<bool> fail(false);
#pragma omp parallel num_threads(nt)
    {
        voro::voro_compute<voro::container> vc(con, nx, ny, nz); voro::voronoicell c; std::vector<double> vv; std::vector<int> fv;
#pragma omp for schedule(dynamic, 32)
        for (int64_t t = 0; t < (int64_t)tasks.size(); ++t) {
            const Task &T = tasks[t]; if (!vc.compute_cell(c, T.ijk, T.q, T.i, T.j, T.k)) { fail.store(true); continue; }
            ExpCell &ec = out[T.pid]; V3 xi(P[3 * T.pid], P[3 * T.pid + 1], P[3 * T.pid + 2]);
            c.vertices(xi.x, xi.y, xi.z, vv); c.face_vertices(fv);
            int nv = (int)vv.size() / 3; ec.v.resize(nv); for (int a = 0; a < nv; ++a) ec.v[a] = V3(vv[3 * a], vv[3 * a + 1], vv[3 * a + 2]);
            V3 cen; for (auto &p : ec.v) cen += p; cen = (1.0 / nv) * cen;
            for (size_t p = 0; p < fv.size();) {
                int m = fv[p]; std::vector<int> f(fv.begin() + p + 1, fv.begin() + p + 1 + m); p += m + 1;
                V3 nrm; for (int a = 0; a < m; ++a) nrm += cross(ec.v[f[a]], ec.v[f[(a + 1) % m]]);          // outward orientation
                if (dot(nrm, ec.v[f[0]] - cen) < 0) std::reverse(f.begin(), f.end());
                ec.faces.push_back(f);
            }
        }
    }
    if (fail.load()) throw std::runtime_error("cell computation failed");
}
}  // namespace

// Writes the Voronoi cells as an XML VTK unstructured grid made of polyhedra (VTK_POLYHEDRON = 42), merged vertices, with cell data:
//   seed_id, region (index of the label combination), on_surface (1 = frozen pair seed), volume, wrong_volume, aspect_ratio, n_faces,
//   label_0 .. label_{K-1} (-1,0,+1 per surface), cell_seed (the seeds as xyz is also written as field data in `seeds.vtp` by ce_export_seeds_vtp)
CE_API int ce_export_vtu(void *h, int n, const double *P, const int *S, const int *fixed, const double *w, double Aref, const char *path, int nthreads) {
    Engine *e = static_cast<Engine *>(h); if (!e || n < 2) return 1;
    try {
        int nt = 1;
#ifdef _OPENMP
        nt = nthreads > 0 ? nthreads : omp_get_max_threads();
#endif
        const int K = e->K; std::vector<ExpCell> cells; extract_cells(P, n, nt, cells);
        std::vector<double> cd(5 * (size_t)n); double info[8];
        if (eval_impl(e, n, P, S, w, Aref, nt, nullptr, info, cd.data(), nullptr, 0, nullptr)) throw std::runtime_error("metrics failed");
        // merged points
        std::vector<V3> pts; std::unordered_map<uint64_t, std::vector<int>> grid; const double q = 1e-9;
        auto key = [&](const V3 &p) { return ((uint64_t)std::llround(p.x / q) * 73856093ull) ^ ((uint64_t)std::llround(p.y / q) * 19349663ull) ^ ((uint64_t)std::llround(p.z / q) * 83492791ull); };
        std::vector<std::vector<int>> cid(n);
        for (int i = 0; i < n; ++i) {
            cid[i].resize(cells[i].v.size());
            for (size_t a = 0; a < cells[i].v.size(); ++a) {
                const V3 &p = cells[i].v[a]; uint64_t k0 = key(p); int found = -1; std::vector<int> &b = grid[k0];
                for (int id : b) if (norm(pts[id] - p) < 1e-8) { found = id; break; }
                if (found < 0) { found = (int)pts.size(); pts.push_back(p); b.push_back(found); }
                cid[i][a] = found;
            }
        }
        // faces in merged point ids; collapsed (zero-area) faces and repeated vertices are removed so every cell stays a closed polyhedron
        std::vector<std::vector<std::vector<int>>> cleanfaces(n);
        for (int i = 0; i < n; ++i) for (auto &f : cells[i].faces) {
            std::vector<int> g; for (int a : f) { int id = cid[i][a]; if (g.empty() || g.back() != id) g.push_back(id); }
            while (g.size() > 1 && g.front() == g.back()) g.pop_back();
            std::vector<int> u = g; std::sort(u.begin(), u.end()); u.erase(std::unique(u.begin(), u.end()), u.end());
            if (g.size() >= 3 && u.size() == g.size()) cleanfaces[i].push_back(g);
        }
        std::map<std::vector<int>, int> regmap; std::vector<int> region(n);
        for (int i = 0; i < n; ++i) { std::vector<int> lab(S + (size_t)i * K, S + (size_t)(i + 1) * K); auto it = regmap.find(lab); if (it == regmap.end()) it = regmap.insert({lab, (int)regmap.size()}).first; region[i] = it->second; }
        FILE *fp = std::fopen(path, "w"); if (!fp) throw std::runtime_error("cannot write file");
        std::fprintf(fp, "<?xml version=\"1.0\"?>\n<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">\n<UnstructuredGrid>\n");
        std::fprintf(fp, "<Piece NumberOfPoints=\"%d\" NumberOfCells=\"%d\">\n<Points>\n<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n", (int)pts.size(), n);
        for (auto &p : pts) std::fprintf(fp, "%.12g %.12g %.12g\n", p.x, p.y, p.z);
        std::fprintf(fp, "</DataArray>\n</Points>\n<Cells>\n<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n");
        std::vector<int64_t> offs; int64_t acc = 0;
        for (int i = 0; i < n; ++i) { std::vector<int> u; for (auto &f : cleanfaces[i]) for (int a : f) u.push_back(a); std::sort(u.begin(), u.end()); u.erase(std::unique(u.begin(), u.end()), u.end());
            for (int id : u) std::fprintf(fp, "%d ", id); std::fprintf(fp, "\n"); acc += (int64_t)u.size(); offs.push_back(acc); }
        std::fprintf(fp, "</DataArray>\n<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n"); for (int64_t o : offs) std::fprintf(fp, "%lld\n", (long long)o);
        std::fprintf(fp, "</DataArray>\n<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n"); for (int i = 0; i < n; ++i) std::fprintf(fp, "42\n");
        std::fprintf(fp, "</DataArray>\n<DataArray type=\"Int64\" Name=\"faces\" format=\"ascii\">\n"); std::vector<int64_t> foffs; int64_t fa = 0;
        for (int i = 0; i < n; ++i) { std::fprintf(fp, "%d", (int)cleanfaces[i].size()); fa += 1;
            for (auto &f : cleanfaces[i]) { std::fprintf(fp, " %d", (int)f.size()); fa += 1 + (int64_t)f.size(); for (int a : f) std::fprintf(fp, " %d", a); }
            std::fprintf(fp, "\n"); foffs.push_back(fa); }
        std::fprintf(fp, "</DataArray>\n<DataArray type=\"Int64\" Name=\"faceoffsets\" format=\"ascii\">\n"); for (int64_t o : foffs) std::fprintf(fp, "%lld\n", (long long)o);
        std::fprintf(fp, "</DataArray>\n</Cells>\n<CellData Scalars=\"region\">\n");
        auto arr_i = [&](const char *name, const std::vector<int> &v) { std::fprintf(fp, "<DataArray type=\"Int32\" Name=\"%s\" format=\"ascii\">\n", name); for (int x : v) std::fprintf(fp, "%d\n", x); std::fprintf(fp, "</DataArray>\n"); };
        auto arr_d = [&](const char *name, const std::vector<double> &v) { std::fprintf(fp, "<DataArray type=\"Float64\" Name=\"%s\" format=\"ascii\">\n", name); for (double x : v) std::fprintf(fp, "%.10g\n", x); std::fprintf(fp, "</DataArray>\n"); };
        std::vector<int> ids(n), onS(n), nfc(n); std::vector<double> vol(n), wv(n), asp(n);
        for (int i = 0; i < n; ++i) { ids[i] = i; onS[i] = fixed ? fixed[i] : 0; vol[i] = cd[5 * i]; wv[i] = cd[5 * i + 1]; asp[i] = cd[5 * i + 2]; nfc[i] = (int)cleanfaces[i].size(); }
        arr_i("region", region); arr_i("seed_id", ids); arr_i("on_surface", onS); arr_d("volume", vol); arr_d("wrong_volume", wv); arr_d("aspect_ratio", asp); arr_i("n_faces", nfc);
        for (int k = 0; k < K; ++k) { std::vector<int> l(n); for (int i = 0; i < n; ++i) l[i] = S[(size_t)i * K + k]; char nm[32]; std::snprintf(nm, sizeof nm, "label_%d", k); arr_i(nm, l); }
        std::fprintf(fp, "</CellData>\n</Piece>\n</UnstructuredGrid>\n</VTKFile>\n"); std::fclose(fp);
        return 0;
    } catch (const std::exception &ex) { g_last_error = ex.what(); return 2; }
}

// seeds as VTK points (XML PolyData, one vertex cell per seed) with region / on_surface
CE_API int ce_export_seeds_vtp(void *h, int n, const double *P, const int *S, const int *fixed, const char *path) {
    Engine *e = static_cast<Engine *>(h); if (!e) return 1; const int K = e->K;
    FILE *fp = std::fopen(path, "w"); if (!fp) return 2;
    std::map<std::vector<int>, int> regmap; std::vector<int> region(n);
    for (int i = 0; i < n; ++i) { std::vector<int> lab(S + (size_t)i * K, S + (size_t)(i + 1) * K); auto it = regmap.find(lab); if (it == regmap.end()) it = regmap.insert({lab, (int)regmap.size()}).first; region[i] = it->second; }
    std::fprintf(fp, "<?xml version=\"1.0\"?>\n<VTKFile type=\"PolyData\" version=\"1.0\" byte_order=\"LittleEndian\">\n<PolyData>\n<Piece NumberOfPoints=\"%d\" NumberOfVerts=\"%d\" NumberOfLines=\"0\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">\n<Points>\n<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n", n, n);
    for (int i = 0; i < n; ++i) std::fprintf(fp, "%.12g %.12g %.12g\n", P[3 * i], P[3 * i + 1], P[3 * i + 2]);
    std::fprintf(fp, "</DataArray>\n</Points>\n<Verts>\n<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n"); for (int i = 0; i < n; ++i) std::fprintf(fp, "%d\n", i);
    std::fprintf(fp, "</DataArray>\n<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n"); for (int i = 0; i < n; ++i) std::fprintf(fp, "%d\n", i + 1);
    std::fprintf(fp, "</DataArray>\n</Verts>\n<PointData Scalars=\"region\">\n<DataArray type=\"Int32\" Name=\"region\" format=\"ascii\">\n"); for (int i = 0; i < n; ++i) std::fprintf(fp, "%d\n", region[i]);
    std::fprintf(fp, "</DataArray>\n<DataArray type=\"Int32\" Name=\"on_surface\" format=\"ascii\">\n"); for (int i = 0; i < n; ++i) std::fprintf(fp, "%d\n", fixed ? fixed[i] : 0);
    std::fprintf(fp, "</DataArray>\n</PointData>\n</Piece>\n</PolyData>\n</VTKFile>\n"); std::fclose(fp); return 0;
}
