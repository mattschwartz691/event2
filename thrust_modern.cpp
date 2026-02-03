// EVENT2 - NLO QCD e+e- annihilation event generator (Modern C++ rewrite)
// Original by M.H. Seymour; C++ port and modernization
// Catani-Seymour dipole subtraction method
// Reference: S.Catani & M.H.Seymour, Phys. Lett. B378 (1996) 287.
// Compile: g++ -O2 -std=c++17 -o event2_cpp2 thrust_modern.cpp

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <algorithm>
#include <fstream>
#include <string>
#include <array>
#include <vector>
#include <optional>
#include <chrono>
#include <filesystem>

// ============================================================
// Constants
// ============================================================
static constexpr double PI = M_PI;
static constexpr double PISQ = PI * PI;
static constexpr double HF = 0.5;
static constexpr int NPERM3 = 2;
static constexpr int NPERM4 = 10;

// ============================================================
// Type aliases
// ============================================================
using P4x7 = double[4][7];

// ============================================================
// Return structs (no global side effects)
// ============================================================
struct ColorDecomp {
    double cf = 0, ca = 0, tf = 0, gg = 0, qq = 0, qp = 0;
};

struct SubThrResult {
    P4x7 q{};
    double s = 0;
    double jac = 0;
};

struct SubForResult {
    P4x7 q{};
    double s = 0;
    double jac = 0;
    bool keep = false;
    ColorDecomp colors;
};

struct MatForResult {
    double m = 0;
    ColorDecomp colors;
};

struct VirThrResult {
    double v = 0;
    ColorDecomp colors;
};

// ============================================================
// Free (stateless) utility functions
// ============================================================
static inline double dot(const P4x7 p, int i, int j) {
    return p[3][i-1]*p[3][j-1] - p[2][i-1]*p[2][j-1]
         - p[1][i-1]*p[1][j-1] - p[0][i-1]*p[0][j-1];
}

// Unified dot: Minkowski dot of column idx of p with 4-vector v
static inline double pvdot(const P4x7 p, const double v[4], int idx) {
    return p[3][idx-1]*v[3] - p[2][idx-1]*v[2] - p[1][idx-1]*v[1] - p[0][idx-1]*v[0];
}

static void pcopy(P4x7 dst, const P4x7 src) { memcpy(dst, src, sizeof(P4x7)); }

// ============================================================
// Epsilon tensors
// ============================================================
static double eps3(int i, const double a[3], const double b[3]) {
    int s[] = {1, -1, 1};
    double aa[2], bb[2];
    int j = 1;
    for (int k = 0; k < 2; k++) {
        if (i == j) j++;
        aa[k] = a[j-1]; bb[k] = b[j-1];
        j++;
    }
    return s[i-1] * (aa[0]*bb[1] - aa[1]*bb[0]);
}

static double eps4(int i, const double a[4], const double b[4], const double c[4]) {
    int s[] = {1, -1, 1, 1};
    double aa[3], bb[3], cc[3];
    int j = 1;
    for (int k = 0; k < 3; k++) {
        if (i == j) j++;
        aa[k] = a[j-1]; bb[k] = b[j-1]; cc[k] = c[j-1];
        j++;
    }
    double result = 0.0;
    for (int jj = 0; jj < 3; jj++)
        result += cc[jj] * eps3(jj+1, aa, bb);
    return s[i-1] * result;
}

// ============================================================
// Dilogarithm
// ============================================================
static double dilog(double x) {
    if (x == 1.0) return PISQ / 6;
    if (x == 0.0) return 0.0;
    if (x > 1.0) return PISQ / 3 - 0.5*log(x)*log(x) - dilog(1.0/x);
    if (x < -1.0) return -PISQ / 6 - 0.5*log(-x)*log(-x) - dilog(1.0/x);
    if (x < 0) return -dilog(-x/(1-x)) - 0.5*log(1-x)*log(1-x);
    if (x > 0.5) return PISQ / 6 - log(x)*log(1-x) - dilog(1-x);
    double result = 0.0, xn = 1.0;
    for (int n = 1; n < 50; n++) { xn *= x; result += xn / (n * (double)n); }
    return result;
}

static double rfunc(double x, double y) {
    return log(x)*log(y) - log(x)*log(1-x) - log(y)*log(1-y) + PISQ/6 - dilog(x) - dilog(y);
}

// ============================================================
// ERT functions (pure functions of momenta)
// ============================================================
#define SQ(x) ((x)*(x))
#define CU(x) ((x)*(x)*(x))

static double erta(const P4x7 p, int i, int j, int k, int l) {
    double s12=2*dot(p,i,j), s13=2*dot(p,i,k), s14=2*dot(p,i,l);
    double s23=2*dot(p,j,k), s24=2*dot(p,j,l), s34=2*dot(p,k,l);
    double s134=s13+s14+s34, s234=s23+s24+s34, s=s12+s13+s14+s23+s24+s34;
    return (s12*SQ(s34) - s13*s24*s34 + s14*s23*s34 + 3*s12*s23*s34
            + 3*s12*s14*s34 + 4*SQ(s12)*s34 - s13*s23*s24 + 2*s12*s23*s24
            - s13*s14*s24 - 2*s12*s13*s24 + 2*SQ(s12)*s24 + s14*SQ(s23)
            + 2*s12*SQ(s23) + SQ(s14)*s23 + 4*s12*s14*s23 + 4*SQ(s12)*s23
            + 2*s12*SQ(s14) + 2*s12*s13*s14 + 4*SQ(s12)*s14 + 2*SQ(s12)*s13
            + 2*CU(s12)) / (2*s13*s134*s234*s24)
          + (s24*s34 + s12*s34 + s13*s24 - s14*s23 + s12*s13) / (s13*SQ(s134))
          + 2*s23*(s-s13) / (s13*s134*s24)
          + s34 / (2*s13*s24);
}

static double ertb(const P4x7 p, int i, int j, int k, int l) {
    double s12=2*dot(p,i,j), s13=2*dot(p,i,k), s14=2*dot(p,i,l);
    double s23=2*dot(p,j,k), s24=2*dot(p,j,l), s34=2*dot(p,k,l);
    double s123=s12+s13+s23, s124=s12+s14+s24, s134=s13+s14+s34, s234=s23+s24+s34;
    double s=s12+s13+s14+s23+s24+s34;
    return (s12*s24*s34 + s12*s14*s34 - s13*SQ(s24) + s13*s14*s24
            + 2*s12*s14*s24) / (s13*s134*s23*s14)
          + s12*(s+s34)*s124 / (s134*s234*s14*s24)
          - (2*s13*s24 + SQ(s14) + s13*s23 + 2*s12*s13) / (s13*s134*s14)
          + s12*s123*s124 / (2*s13*s14*s23*s24);
}

static double ertc(const P4x7 p, int i, int j, int k, int l) {
    double s12=2*dot(p,i,j), s13=2*dot(p,i,k), s14=2*dot(p,i,l);
    double s23=2*dot(p,j,k), s24=2*dot(p,j,l), s34=2*dot(p,k,l);
    double s134=s13+s14+s34, s234=s23+s24+s34;
    double result = -(5*s12*SQ(s34) + 2*s12*s24*s34 + 2*s12*s23*s34 + 2*s12*s14*s34
                + 2*s12*s13*s34 + 4*SQ(s12)*s34 - s13*SQ(s24) + s14*s23*s24
                + s13*s23*s24 + s13*s14*s24 - s12*s14*s24 - SQ(s13)*s24
                - 3*s12*s13*s24 - s14*SQ(s23) - SQ(s14)*s23 + s13*s14*s23
                - 3*s12*s14*s23 - s12*s13*s23) / (4*s134*s234*SQ(s34))
             + (3*s12*SQ(s34) - 3*s13*s24*s34 + 3*s12*s24*s34 + 3*s14*s23*s34
                - s13*SQ(s24) - s12*s23*s34 + 6*s12*s14*s34 + 2*s12*s13*s34
                - 2*SQ(s12)*s34 + s14*s23*s24 - 3*s13*s23*s24 - 2*s13*s14*s24
                + 4*s12*s14*s24 + 2*s12*s13*s24 + 3*s14*SQ(s23) + 2*SQ(s14)*s23
                + 2*SQ(s14)*s12 + 2*SQ(s12)*s14 + 6*s12*s14*s23 - 2*s12*SQ(s13)
                - 2*SQ(s12)*s13) / (4*s13*s134*s234*s34)
             + (2*s12*SQ(s34) - 2*s13*s24*s34 + s12*s24*s34 + 4*s13*s23*s34
                + 4*s12*s14*s34 + 2*s12*s13*s34 + 2*SQ(s12)*s34 - s13*SQ(s24)
                + 3*s14*s23*s24 + 4*s13*s23*s24 - 2*s13*s14*s24 + 4*s12*s14*s24
                + 2*s12*s13*s24 + 2*s14*SQ(s23) + 4*s13*SQ(s23) + 2*s13*s14*s23
                + 2*s12*s14*s23 + 4*s12*s13*s23 + 2*s12*SQ(s14) + 4*SQ(s12)*s13
                + 4*s12*s13*s14 + 2*SQ(s12)*s14) / (4*s13*s134*s24*s34);
    result -= (s12*SQ(s34) - 2*s14*s24*s34 - 2*s13*s24*s34 - s14*s23*s34
                + s13*s23*s34 + s12*s14*s34 + 2*s12*s13*s34 - 2*SQ(s14)*s24
                - 4*s13*s14*s24 - 4*SQ(s13)*s24 - SQ(s14)*s23 - SQ(s13)*s23
                + s12*s13*s14 - s12*SQ(s13)) / (2*s13*s34*SQ(s134));
    result += (s12*SQ(s34) - 4*s14*s24*s34 - 2*s13*s24*s34 - 2*s14*s23*s34
                - 4*s13*s23*s34 - 4*s12*s14*s34 - 4*s12*s13*s34 - 2*s13*s14*s24
                + 2*SQ(s13)*s24 + 2*SQ(s14)*s23 - 2*s13*s14*s23 - s12*SQ(s14)
                - 6*s12*s13*s14 - s12*SQ(s13)) / (4*SQ(s34)*SQ(s134));
    return result;
}

static double ertd(const P4x7 p, int i, int j, int k, int l) {
    double s12=2*dot(p,i,j), s13=2*dot(p,i,k), s14=2*dot(p,i,l);
    double s23=2*dot(p,j,k), s24=2*dot(p,j,l), s34=2*dot(p,k,l);
    double s123=s12+s13+s23, s134=s13+s14+s34;
    return (s13*s23*s34 + s12*s23*s34 - SQ(s12)*s34 + s13*s23*s24
            + 2*s12*s23*s24 - s14*SQ(s23) + s12*s13*s24 + s12*s14*s23
            + s12*s13*s14) / (SQ(s13)*SQ(s123))
          - (s12*SQ(s34) - s13*s24*s34 + s12*s24*s34 - s14*s23*s34
             - s12*s23*s34 - s13*SQ(s24) + s14*s23*s24 - s13*s23*s24
             - SQ(s13)*s24 + s14*SQ(s23)) / (SQ(s13)*s123*s134);
}

static double erte(const P4x7 p, int i, int j, int k, int l) {
    double s12=2*dot(p,i,j), s13=2*dot(p,i,k), s14=2*dot(p,i,l);
    double s23=2*dot(p,j,k), s24=2*dot(p,j,l), s34=2*dot(p,k,l);
    double s123=s12+s13+s23, s134=s13+s14+s34, s234=s23+s24+s34;
    return (s12*s23*s34 - s12*s24*s34 + s12*s14*s34 + s12*s13*s34 + s13*SQ(s24)
            - s14*s23*s24 + s13*s23*s24 + s13*s14*s24 + SQ(s13)*s24 - s14*SQ(s23)
            - SQ(s14)*s23 - s13*s14*s23) / (s13*s23*s123*s134)
          - s12*(s12*s34 - s23*s24 - s13*s24 - s14*s23
                 - s14*s13) / (s13*s23*SQ(s123))
          - (s14+s13)*(s24+s23)*s34 / (s13*s23*s134*s234);
}

// ============================================================
// LEI functions (pure functions of momenta + reference vector)
// ============================================================
static double leia(const P4x7 p, const double q[4], int i, int j, int k, int l) {
    double p12=2*dot(p,i,j), p13=2*dot(p,i,k), p14=2*dot(p,i,l);
    double p23=2*dot(p,j,k), p24=2*dot(p,j,l), p34=2*dot(p,k,l);
    double p15=p23+p24+p34, p25=p13+p14+p34;
    double q2=p12+p13+p14+p23+p24+p34;
    double p1k=pvdot(p,q,i), p2k=pvdot(p,q,j), p3k=pvdot(p,q,k), p4k=pvdot(p,q,l);
    double result = 0;
    result += p1k*p2k * (-2*q2*p12*p25 - q2*p14*p25 - q2*p23*p25 + p12*p13*p25
              + p12*p24*p25 + 2*p12*p25*p34 - p13*p23*p25 - 2*p13*p24*p25
              - p13*p25*p34 + 2*p14*p15*p24 - 2*p14*p23*p25 - p14*p24*p25
              - 2*p15*p23*p25 - 2*p15*p24*p25 - 2*p15*p25*p34 - p24*p25*p34);
    result += p1k*p3k * (-q2*p12 + q2*p24 + p12*p13 + p14*p24 + 2*p15*p24 - p24*p34) * p25;
    result += p1k*p4k * (-q2*p12 - q2*p23 + p12*p13 + p12*p34 - p14*p23) * p25;
    result += SQ(p1k) * (q2*p23 + q2*p24 - p13*p23 - p13*p24 - p24*p34) * p25;
    result += p2k*p3k * (-q2*p12*p25 - q2*p14*p25 - 2*p12*p15*p25 + p12*p24*p25
              + p12*p25*p34 + 2*p14*p15*p24 - p14*p23*p25 - 4*p15*p23*p25
              - 2*p15*p24*p25 - 2*p15*p25*p34);
    result += p2k*p4k * (-q2*p12*p25 + q2*p13*p25 + p12*p24*p25 + 2*p13*p15*p25
              + p13*p23*p25 - p13*p25*p34 + 2*p14*p15*p24 - 2*p15*p23*p25
              - 2*p15*p24*p25);
    result += SQ(p2k) * (q2*p13 + q2*p14 + 2*p13*p15 - p13*p24 - p13*p34 - p14*p24 + 2*p15*p34) * p25;
    result += p3k*p4k * (-2*p12*p15 + p12*p34 - p13*p24 - p14*p23 - 2*p15*p23 - p15*p25) * p25;
    result += SQ(p3k) * (p14 + 2*p15) * p24 * p25;
    result += SQ(p4k) * p13 * p23 * p25;
    return result / (p15 * SQ(p25) * p13 * p24);
}

static double leib(const P4x7 p, const double q[4], int i, int j, int k, int l) {
    double p12=2*dot(p,i,j), p13=2*dot(p,i,k), p14=2*dot(p,i,l);
    double p23=2*dot(p,j,k), p24=2*dot(p,j,l), p34=2*dot(p,k,l);
    double p15=p23+p24+p34, p25=p13+p14+p34, p35=p12+p14+p24, p45=p12+p13+p23;
    double q2=p12+p13+p14+p23+p24+p34;
    double p1k=pvdot(p,q,i), p2k=pvdot(p,q,j), p3k=pvdot(p,q,k), p4k=pvdot(p,q,l);
    double result = 0;
    result += p1k*p2k * (-4*q2*p14*p24*p45 - 2*p12*p15*p25*p34 - p12*p15*p25*p35
              - p12*p15*p25*p45 + 8*p13*p15*p23*p24 + 4*p13*p15*p24*p34
              + 4*p13*p15*SQ(p24) + 4*p14*p15*p23*p24 + 2*p14*p15*p24*p45
              + 2*p14*p24*p25*p45 - 4*p15*p23*p24*p25 + 4*p15*p23*p24*p34);
    result += p1k*p3k * (-p12*p14*p15*p25 - 2*p12*p14*p24*p45 + p12*p15*p24*p25
              + 4*p12*p15*p24*p34 - SQ(p12)*p15*p25 - 4*p13*p15*SQ(p24)
              + 4*p14*p15*p23*p24);
    result += p1k*p4k * (-p12*p13*p15*p25 - 2*p12*p14*p24*p45 + p12*p15*p23*p25
              - SQ(p12)*p15*p25 + 4*p13*p15*p23*p24 + 4*p14*p15*p23*p24);
    result += SQ(p1k) * (2*q2*p14*p24*p45 - 2*p12*p14*p24*p45 + p12*SQ(p15)*p25
              - 2*p14*p24*p25*p45 - 4*p15*p23*p24*p34);
    result += p2k*p3k * (4*p12*p13*p15*p24 + p12*p14*p15*p25 - 2*p12*p14*p24*p45
              - p12*p15*p24*p25 - SQ(p12)*p15*p25 + 4*p13*p15*p23*p24
              + 4*p13*p15*SQ(p24));
    result += p2k*p4k * (-4*p12*p13*p15*p24 + p12*p13*p15*p25 - 8*p12*p14*p15*p24
              - 2*p12*p14*p24*p45 - p12*p15*p23*p25 - 4*p12*p15*p24*p34
              - SQ(p12)*p15*p25 - 4*p13*p14*p15*p24 + 4*p13*p15*p23*p24
              + 4*p13*p15*SQ(p24) - 4*SQ(p13)*p15*p24);
    result += SQ(p2k) * (2*q2*p14*p24*p45 - 2*p12*p14*p24*p45 + p12*p15*SQ(p25)
              - 4*p13*p14*p15*p24 - 4*p13*p15*p24*p34 - 4*SQ(p13)*p15*p24
              - 2*p14*p15*p24*p45);
    result += p3k*p4k * (-2*p12*p25 - 4*p14*p24) * p12*p15;
    result += SQ(p3k) * (-4*p12*p14*p15*p24);
    return result / (2*p13*p14*p15*p23*p24*p25);
}

static double leic(const P4x7 p, const double q[4], int i, int j, int k, int l) {
    double p12=2*dot(p,i,j), p13=2*dot(p,i,k), p14=2*dot(p,i,l);
    double p23=2*dot(p,j,k), p24=2*dot(p,j,l), p34=2*dot(p,k,l);
    double p15=p23+p24+p34, p25=p13+p14+p34;
    double q2=p12+p13+p14+p23+p24+p34;
    double p1k=pvdot(p,q,i), p2k=pvdot(p,q,j), p3k=pvdot(p,q,k), p4k=pvdot(p,q,l);
    double result = 0;
    result += p1k*p2k * (-4*p12*p13*p15*p25*p34 + 6*p12*p13*p24*p25*p34
              - 2*p12*p14*p15*p25*p34 - 2*p12*p14*p24*p25*p34
              - 2*p12*p15*p25*SQ(p34) + 2*p12*p24*p25*SQ(p34)
              + 4*p13*p14*p15*p24*p34 - 2*p13*p14*p15*p25*p34
              - 3*p13*p14*p23*p24*p25 - p13*p14*SQ(p24)*p25 + p13*SQ(p14)*p15*p24
              - 2*p13*p15*p23*p25*p34 + p13*p15*p24*p25*p34 - p13*p15*p24*SQ(p34)
              - p13*p15*p25*SQ(p34) + p13*p23*p24*p25*p34 - 2*p13*SQ(p24)*p25*p34
              + 6*SQ(p13)*p14*p15*p24 - SQ(p13)*p23*p24*p25 + SQ(p13)*p24*p25*p34
              - 3*SQ(p13)*SQ(p24)*p25 + CU(p13)*p15*p24 - p14*p15*p23*p25*p34
              - 2*p14*p15*p24*p25*p34 - 2*p14*p15*p25*SQ(p34)
              - 3*p14*p23*p24*p25*p34 + p14*p24*p25*SQ(p34) - 2*p14*SQ(p24)*p25*p34
              - SQ(p14)*p15*p25*p34 - SQ(p14)*p24*p25*p34 + p15*p23*p25*SQ(p34)
              + p15*p24*p25*SQ(p34) + p15*p25*CU(p34) + p24*p25*CU(p34)
              - SQ(p24)*p25*SQ(p34));
    result += p1k*p3k * (3*p12*p13*p34 - p12*p14*p34 - p12*SQ(p34) + p13*p14*p24
              + 2*p13*p15*p34 - SQ(p13)*p24 - p14*p15*p34 + 3*p14*p24*p34
              + p15*SQ(p34) - 3*p24*SQ(p34)) * p24*p25;
    result += p1k*p4k * (-2*p12*p13*p15*p34 + 3*p12*p13*p24*p34 - p12*p14*p15*p34
              - p12*p14*p24*p34 - 3*p12*p15*SQ(p34) + 3*p12*p24*SQ(p34)
              - p13*p14*p23*p24 - p13*p15*p23*p34 - 2*p13*p15*p24*p34
              - 2*p13*p23*p24*p34 + SQ(p13)*p23*p24 + 2*p14*p15*p23*p34
              - 3*p14*p23*p24*p34 + p23*p24*SQ(p34)) * p25;
    result += SQ(p1k) * (2*p13*p15 - 3*p13*p23 - 3*p13*p24 + p14*p15 + p14*p23
              + p14*p24 + 3*p15*p34 + p23*p34 - 3*p24*p34) * p24*p25*p34;
    result += p2k*p3k * (-2*p12*p13*p15*p25*p34 + p12*p13*p24*p25*p34
              - p12*p14*p15*p25*p34 - 3*p12*p14*p24*p25*p34 - p12*p15*p25*SQ(p34)
              + p12*p24*p25*SQ(p34) + 2*p13*p14*p15*p24*p34 - p13*p14*p15*p25*p34
              - p13*p14*p23*p24*p25 - 2*p13*p14*p24*p25*p34 + p13*p14*SQ(p24)*p25
              - 2*p13*SQ(p14)*p15*p24 - 4*p13*p15*p23*p25*p34 - 2*p13*p15*p25*SQ(p34)
              + 2*SQ(p13)*p14*p15*p24 - 2*p14*p15*p23*p25*p34 - 3*p14*p15*p24*p25*p34
              - 2*p14*p15*p25*SQ(p34) - 3*p14*p23*p24*p25*p34 - p14*SQ(p24)*p25*p34
              - SQ(p14)*p24*p25*p34);
    result += p2k*p4k * (-p12*p13*p15*p25*p34 + 2*p12*p13*p24*p25*p34
              - 2*p12*p14*p15*p25*p34 - 2*p12*p14*p24*p25*p34
              - 2*p12*p24*p25*SQ(p34) + 4*p13*p14*p15*p24*p34
              - p13*p14*p15*p25*p34 + p13*p14*p24*p25*p34
              - 2*p13*p15*p23*p25*p34 - 3*p13*p15*p24*p25*p34
              - p13*p15*p25*SQ(p34) + 3*p13*p23*p24*p25*p34
              - 2*p13*p24*p25*SQ(p34) + p13*SQ(p24)*p25*p34
              + 2*SQ(p13)*p14*p15*p24 - 2*SQ(p13)*p15*p24*p34
              + 2*SQ(p13)*p15*p25*p34 + SQ(p13)*p23*p24*p25
              - SQ(p13)*SQ(p24)*p25 - 2*CU(p13)*p15*p24
              - 2*p14*p15*p23*p25*p34 - 4*p14*p15*p24*p25*p34);
    result += SQ(p2k) * (2*p13*p14*p15 + p13*p14*p24 + p13*p15*p34 - p13*p24*p34
              + 2*SQ(p13)*p15 - SQ(p13)*p24 + 2*p14*p15*p34 + 2*p14*p24*p34
              + 2*SQ(p14)*p15 + 2*SQ(p14)*p24) * p25*p34;
    result += p3k*p4k * (-p12*p13*p15*p34 + 2*p12*p13*p24*p34 - p12*p14*p15*p34
              - p12*p15*SQ(p34) + 2*p12*p24*SQ(p34) - 2*p13*p14*p23*p24
              - 2*p13*p15*p23*p34 - 2*p13*SQ(p24)*p34 - 2*SQ(p13)*SQ(p24)
              - 2*p14*p23*p24*p34) * p25;
    result += SQ(p3k) * (2*p13*p14*p24 + 2*p13*p15*p34 + 2*p14*p24*p34) * p24*p25;
    result += SQ(p4k) * (2*p12*p15*p34 + 2*p13*p23*p24 + 2*p23*p24*p34) * p13*p25;
    return result / (2*p15*SQ(p25)*p13*SQ(p34)*p24);
}

static double leid(const P4x7 p, const double q[4], int ii, int jj, int kkk, int ll) {
    int i=jj, j=ll, k=kkk, l=ii;
    double p12=2*dot(p,i,j), p13=2*dot(p,i,k), p14=2*dot(p,i,l);
    double p23=2*dot(p,j,k), p24=2*dot(p,j,l), p34=2*dot(p,k,l);
    double p15=p23+p24+p34, p25=p13+p14+p34;
    double p1k=pvdot(p,q,i), p2k=pvdot(p,q,j), p3k=pvdot(p,q,k), p4k=pvdot(p,q,l);
    double result = 0;
    result += p1k*p2k * (-2*p12*p25*p34 - 4*p13*p14*p15 - 2*p13*p15*p34
              + 2*p13*p24*p25 - 2*p14*p15*p34 + 2*p14*p23*p25) / p25;
    result += p1k*p3k * (-p12*p34 - 2*p14*p24 + p24*p25);
    result += p1k*p4k * (-p12*p34 - 2*p13*p23 + p23*p25);
    result += SQ(p1k) * (p23 + p24) * p34;
    result += p2k*p3k * (-p12*p25*p34 - 4*p13*p14*p15 - 2*p13*p15*p34
              + 3*p14*p15*p25 - 2*p14*p15*p34 - 2*p14*p24*p25) / p25;
    result += p2k*p4k * (-p12*p25*p34 - 4*p13*p14*p15 + 3*p13*p15*p25
              - 2*p13*p15*p34 - 2*p13*p23*p25 - 2*p14*p15*p34) / p25;
    result += SQ(p2k) * (p13 + p14) * p34;
    result += p3k*p4k * (-2*p12*p34 + 2*p13*p24 + 2*p14*p23);
    result += SQ(p3k) * (-2*p14*p24);
    result += SQ(p4k) * (-2*p13*p23);
    return result / (p15*p25*SQ(p34));
}

static double leie(const P4x7 p, const double q[4], int ii, int jj, int kkk, int ll) {
    int i=jj, j=ll, k=kkk, l=ii;
    double p12=2*dot(p,i,j), p13=2*dot(p,i,k), p14=2*dot(p,i,l);
    double p23=2*dot(p,j,k), p24=2*dot(p,j,l), p34=2*dot(p,k,l);
    double p15=p23+p24+p34, p25=p13+p14+p34, p45=p12+p13+p23;
    double q2=p12+p13+p14+p23+p24+p34;
    double p1k=pvdot(p,q,i), p2k=pvdot(p,q,j), p3k=pvdot(p,q,k), p4k=pvdot(p,q,l);
    double result = 0;
    result += p1k*p2k * (-2*q2*p13*p15*p25 + q2*p23*SQ(p25) + 2*p13*p14*p15*p25
              - 4*p14*p15*p25*p45 - p14*p23*SQ(p25) + 2*SQ(p14)*p15*p45
              - 2*p15*p23*p25*p34 + 2*p15*SQ(p25)*p45
              - p23*SQ(p25)*p45) / (p13*p25*p45);
    result += p1k*p3k * (-2*q2*p13*p15 + q2*p23*p25 - 2*p12*p14*p15
              - p14*p23*p25 - 2*p15*p23*p34 + 2*p15*p25*p45
              - p23*p25*p45) / (p13*p45);
    result += p1k*p4k * (2*q2*p25 + 2*p13*p15 - 2*p14*p25 - 2*p15*p25
              - 2*p15*p34 - 2*p25*p45) * p23 / (p13*p45);
    result += SQ(p1k) * (-2*p15*p23*p34) / (p13*p45);
    result += p2k*p3k * (-2*p12*p15*p25 + 2*p13*p15*p25 + 2*p14*p15*p45
              - 2*p23*SQ(p25)) * p14 / (p13*p25*p45);
    result += p2k*p4k * (q2*p23*SQ(p25) + 2*p12*p15*p25*p34 - 2*p13*p15*p24*p25
              + 2*p14*p15*p23*p25 - 2*p14*p15*p25*p45 - p14*p23*SQ(p25)
              + 2*SQ(p14)*p15*p45 - p15*p23*SQ(p25)) / (p13*p25*p45);
    result += SQ(p2k) * (2*p13*p15 - p23*p25) * p14 / (p13*p45);
    result += p3k*p4k * (-2*q2*p13*p15 + q2*p23*p25 - 2*p12*p14*p15
              + 2*p13*p15*p23 - p14*p23*p25 - 3*p15*p23*p25
              + 2*p15*p25*p45) / (p13*p45);
    result += SQ(p3k) * (-2*p12*p15 - p23*p25) * p14 / (p13*p45);
    result += SQ(p4k) * (2*p15*p23) / p45;
    return result / (p15*p25*p34);
}

// ============================================================
// Virtual ERT/LEI (pure functions)
// ============================================================
struct VirtDecomp {
    double cf_part = 0;
    double ca_part = 0;
    double tf_part = 0;
    double total = 0;
};

static VirtDecomp ertv_func(const P4x7 p, double CF_val, double CA_val) {
    double emsq = dot(p,5,5);
    double y12=2*dot(p,1,2)/emsq, y13=2*dot(p,1,3)/emsq, y23=2*dot(p,2,3)/emsq;
    double l12=log(y12), l13=log(y13), l23=log(y23);
    double cf_part = y12/(y12+y13) + y12/(y12+y23) + (y12+y23)/y13 + (y12+y13)/y23
        + l13*(4*SQ(y12)+2*y12*y13+4*y12*y23+y13*y23)/SQ(y12+y23)
        + l23*(4*SQ(y12)+2*y12*y23+4*y12*y13+y13*y23)/SQ(y12+y13)
        - 2*((SQ(y12)+SQ(y12+y13))/(y13*y23)*rfunc(y12,y23)
             +(SQ(y12)+SQ(y12+y23))/(y13*y23)*rfunc(y12,y13)
             +(SQ(y13)+SQ(y23))/(y13*y23*(y13+y23))
             -2*l12*(SQ(y12)/SQ(y13+y23)+2*y12/(y13+y23)));
    double ca_part = l13*y13/(y12+y23) + l23*y23/(y12+y13)
        + (SQ(y12)+SQ(y12+y13))/(y13*y23)*rfunc(y12,y23)
        + (SQ(y12)+SQ(y12+y23))/(y13*y23)*rfunc(y12,y13)
        + (SQ(y13)+SQ(y23))/(y13*y23*(y13+y23))
        - 2*l12*(SQ(y12)/SQ(y13+y23)+2*y12/(y13+y23))
        - rfunc(y13,y23)*(y13/y23+y23/y13+2*y12/(y13*y23));
    double result = CF_val*(CF_val*cf_part + CA_val*ca_part);
    VirtDecomp vd;
    vd.cf_part = cf_part;
    vd.ca_part = ca_part;
    vd.tf_part = 0.0;
    vd.total = 16*PISQ/emsq * result;
    return vd;
}

static VirtDecomp leiv_func(const P4x7 p, const double kv[4], double CF_val, double CA_val) {
    double emsq = dot(p,5,5);
    double y12=2*dot(p,1,2)/emsq, y13=2*dot(p,1,3)/emsq, y23=2*dot(p,2,3)/emsq;
    double l12=log(y12), l13=log(y13), l23=log(y23);
    double p1k=pvdot(p,kv,1), p2k=pvdot(p,kv,2), p3k=pvdot(p,kv,3);
    double kk = kv[3]*kv[3]-kv[2]*kv[2]-kv[1]*kv[1]-kv[0]*kv[0];
    double a = (p3k*y12+p2k*y13-p1k*y23)/(y12*y13*emsq);
    double b = (p1k*y23+p3k*y12-p2k*y13)/(y12*y23*emsq);
    double cc = (p2k*y13+p1k*y23-p3k*y12)/(y23*y13*emsq);
    double d_arg = 4*(kk/emsq-a*b*y12-a*cc*y13-b*cc*y23)/(-y12*y13*y23);
    double d = sqrt(std::max(0.0, d_arg));

    double cf1 = rfunc(y13,y12)*y12 - rfunc(y23,y12)*SQ(y12)/y13
        - l12*y12*y13/SQ(y13+y23) - l23*y12 + y12/2*(y23-y13)/(y23+y13);
    double ca1 = -rfunc(y13,y12)*y12/2 + rfunc(y23,y12)*SQ(y12)/y13/2 + rfunc(y23,y13)*y12/2
        + l12*y12*y13/SQ(y13+y23)/2 - y12*y23/(y23+y13)/2;
    double cf2 = rfunc(y23,y12)*y12 - rfunc(y13,y12)*SQ(y12)/y23
        - l12*y12*y23/SQ(y13+y23) - l13*y12 + y12/2*(y13-y23)/(y13+y23);
    double ca2 = -rfunc(y23,y12)*y12/2 + rfunc(y13,y12)*SQ(y12)/y23/2 + rfunc(y23,y13)*y12/2
        + l12*y12*y23/SQ(y13+y23)/2 - y12*y13/(y13+y23)/2;
    double cf3 = rfunc(y13,y12)*y12 + rfunc(y23,y12)*y12 - 2*l12*y12
        - l13*y12*y23/2/SQ(y12+y23)*(1+y12+y23)
        - l23*y12*y13/2/SQ(y12+y13)*(1+y12+y13)
        - y12/2*(y13/(y12+y13)+y23/(y12+y23));
    double ca3 = -rfunc(y13,y12)*y12/2 - rfunc(y23,y12)*y12/2 + rfunc(y23,y13)*y12
        + l12*y12 + l13*y12*y13/(y12+y23)/2 + l23*y12*y23/(y12+y13)/2;
    double cf4 = rfunc(y13,y12)*y12/4/y23*(y12-SQ(y12)-y12*y23+2*SQ(y12)*y23+2*y12*SQ(y23)+CU(y23))
        + rfunc(y23,y12)*y12/4/y13*(y12-SQ(y12)-y12*y13+2*SQ(y12)*y13+2*y12*SQ(y13)+CU(y13))
        + l12*SQ(y12)/4/(y13+y23)*(y13+y23-2*y13*y23)
        - l13*y12/8/(y12+y23)*y13*(y12+y13)*(y23-2*y12)
        - l23*y12/8/(y12+y13)*y23*(y12+y23)*(y13-2*y12)
        + y12/8*(y13+y23-2*y13*y23);
    double ca4 = -rfunc(y13,y12)*y12/8/y23*(y12-SQ(y12)-y12*y23+2*SQ(y12)*y23+2*y12*SQ(y23)+CU(y23))
        - rfunc(y23,y12)*y12/8/y13*(y12-SQ(y12)-y12*y13+2*SQ(y12)*y13+2*y12*SQ(y13)+CU(y13))
        + rfunc(y13,y23)*y12/8*(SQ(1-y13)+SQ(1-y23))
        - l12*SQ(y12)/8/(y13+y23)*(y13+y23-2*y13*y23)
        - l13*y12/8*y13*(y12+y13) - l23*y12/8*y23*(y12+y23)
        - y12/8*(y13+y23-2*y13*y23);

    double cf_tot = (a-b)*(a-cc)*cf1 + (b-cc)*(b-a)*cf2 + (cc-a)*(cc-b)*cf3 + d*d*cf4;
    double ca_tot = (a-b)*(a-cc)*ca1 + (b-cc)*(b-a)*ca2 + (cc-a)*(cc-b)*ca3 + d*d*ca4;
    double result = CF_val*(CF_val*cf_tot + CA_val*ca_tot);
    VirtDecomp vd;
    vd.cf_part = cf_tot;
    vd.ca_part = ca_tot;
    vd.tf_part = 0.0;
    vd.total = 16*PISQ*result;
    return vd;
}

// ============================================================
// C-parameter observable (free function, no state)
// ============================================================
static double calccp(const P4x7 p, int n) {
    double psum = 0;
    for (int ii = 1; ii <= n; ii++)
        psum += sqrt(SQ(p[0][ii-1]) + SQ(p[1][ii-1]) + SQ(p[2][ii-1]));
    double theta[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
    for (int kk = 1; kk <= n; kk++) {
        double pmag = sqrt(SQ(p[0][kk-1]) + SQ(p[1][kk-1]) + SQ(p[2][kk-1]));
        if (pmag > 0)
            for (int ii = 0; ii < 3; ii++)
                for (int jj = 0; jj < 3; jj++)
                    theta[ii][jj] += p[ii][kk-1] * p[jj][kk-1] / pmag;
    }
    for (int ii = 0; ii < 3; ii++)
        for (int jj = 0; jj < 3; jj++)
            theta[ii][jj] /= psum;
    double trsq = 0;
    for (int ii = 0; ii < 3; ii++)
        for (int jj = 0; jj < 3; jj++)
            trsq += theta[ii][jj] * theta[jj][ii];
    double cp = 1.5 * (1.0 - trsq);
    return std::max(0.0, std::min(1.0, cp));
}

// ============================================================
// Histogram with RAII (std::vector)
// ============================================================
struct Histogram {
    std::string name;
    int nbins = 0;
    double xmin = 0, xmax = 0;
    std::vector<double> bins;
    double overflow = 0, underflow = 0;

    Histogram() = default;
    Histogram(const std::string& nm, int nb, double lo, double hi)
        : name(nm), nbins(nb), xmin(lo), xmax(hi), bins(nb, 0.0) {}

    void fill(double x, double w) {
        if (x < xmin) underflow += w;
        else if (x >= xmax) overflow += w;
        else {
            int b = static_cast<int>((x - xmin) / (xmax - xmin) * nbins);
            b = std::min(b, nbins - 1);
            bins[b] += w;
        }
    }

    void scale(double f) {
        for (auto& b : bins) b *= f;
        overflow *= f;
        underflow *= f;
    }

    void write(const char* fn) const {
        double dx = (xmax - xmin) / nbins;
        std::ofstream f(fn);
        f << "# " << name << "\n";
        for (int i = 0; i < nbins; i++) {
            double x = xmin + (i + 0.5) * dx;
            char buf[64];
            snprintf(buf, 64, "%.6e %.6e\n", x, bins[i] / dx);
            f << buf;
        }
    }
};

// ============================================================
// Subtraction permutation tables (constexpr where possible)
// ============================================================
static constexpr int SUBTHR_IPERM[2][3] = {{1,3,2},{2,3,1}};
static constexpr int SUBTHR_IJF[2] = {1,2};
static constexpr int SUBTHR_KF[2] = {2,1};

static constexpr int SUBFOR_IPERM[10][4] = {
    {1,3,2,4},{1,3,4,2},{1,4,2,3},{1,4,3,2},
    {2,4,1,3},{2,4,3,1},{2,3,1,4},{2,3,4,1},
    {3,4,1,2},{3,4,2,1}
};
static constexpr int SUBFOR_IJF[10] = {1,1,1,1,2,2,2,2,3,3};
static constexpr int SUBFOR_KF[10]  = {2,3,2,3,1,3,1,3,1,2};
static constexpr int SUBFOR_LF[10]  = {3,2,3,2,3,1,3,1,2,1};

// ============================================================
// Main Event2 class - ALL state encapsulated
// ============================================================
class Event2 {
public:
    // Physics constants (set in init)
    double CA = 3.0;
    double CF = 4.0 / 3.0;
    double TR = 0.5;
    double CUTOFF = 1e-12;
    double CUTUP = 1.0;
    int METYPE = 1;
    int NF = 5;
    double ONF = 0.2;
    int NPOW1 = 2, NPOW2 = 2;
    double XPOW1 = 0.5, XPOW2 = 0.5;
    double COSP = 1.0, COSM = 1.0, COSZ = 0.0;
    double CQ = 0.0;
    double FPAL2 = 0.0;
    double NRM = 0.0;

    // RNG (same type as original for reproducibility)
    std::mt19937_64 rng_engine;
    std::uniform_real_distribution<double> rng_dist{0.0, 1.0};

    // Histograms
    std::array<Histogram, 100> hist;  // indexed by id

    // Cross-section accumulators
    std::array<double, 12> csum{};
    std::array<double, 12> csqr{};
    std::array<double, 12> cs{};

    // --------------------------------------------------------
    // RNG helpers
    // --------------------------------------------------------
    double rng() { return rng_dist(rng_engine); }

    void rangen(int n, double* r) {
        for (int i = 0; i < n; i++) r[i] = rng();
    }

    // --------------------------------------------------------
    // Jacobian
    // --------------------------------------------------------
    double jactwo(const P4x7 p) {
        double cp = dot(p,1,7)*dot(p,5,5) / (dot(p,1,5)*dot(p,7,5));
        double cm = dot(p,1,6)*dot(p,5,5) / (dot(p,1,5)*dot(p,6,5));
        return (COSZ + COSP*cp*cp + COSM*cm*cm)*3 / (3*COSZ + 4*COSP + 4*COSM);
    }

    // --------------------------------------------------------
    // Phase space: gentwo
    // --------------------------------------------------------
    std::optional<double> gentwo(double em, P4x7 p) {
        double r[5]; rangen(5, r);
        double e = em / 2;
        double tot = 4*COSP + 4*COSM + 3*COSZ;
        double c;
        if (r[0]*tot < 4*COSP) c = 2*std::max({r[1],r[2],r[3]}) - 1;
        else if (r[0]*tot < 4*COSP + 4*COSM) c = 2*std::min({r[1],r[2],r[3]}) - 1;
        else c = 2*r[1] - 1;
        double s = 1 - c*c;
        if (s < 0) return std::nullopt;
        s = sqrt(s);
        double a = 2*PI*r[4];
        double ca2 = cos(a), sa = sin(a);
        p[0][0]= e*ca2*s; p[1][0]= e*sa*s; p[2][0]= e*c; p[3][0]=e;
        p[0][1]=-e*ca2*s; p[1][1]=-e*sa*s; p[2][1]=-e*c; p[3][1]=e;
        p[0][4]=0; p[1][4]=0; p[2][4]=0;  p[3][4]=2*e;
        p[0][5]=0; p[1][5]=0; p[2][5]=e;  p[3][5]=e;
        p[0][6]=0; p[1][6]=0; p[2][6]=-e; p[3][6]=e;
        return 1.0 / (16*PI*em*em);
    }

    // --------------------------------------------------------
    // Phase space: gtperp2
    // --------------------------------------------------------
    bool gtperp2(double ptdq, P4x7 p, int i, int j, int k, double cvec[4], double dvec[4]) {
        double dij = dot(p,i,j), dik = dot(p,i,k), djk = dot(p,j,k);
        if (dik <= 0 || djk <= 0) return false;
        double ptf = ptdq / sqrt(dik*djk);
        for (int l = 0; l < 4; l++)
            cvec[l] = ptf * (dij*p[l][k-1] - djk*p[l][i-1] - dik*p[l][j-1]);
        double pi[4], pj[4];
        for (int l = 0; l < 4; l++) { pi[l] = p[l][i-1]; pj[l] = p[l][j-1]; }
        for (int l = 0; l < 4; l++)
            dvec[l] = eps4(l+1, pi, pj, cvec) / dij;
        return true;
    }

    // --------------------------------------------------------
    // Phase space: gendip
    // --------------------------------------------------------
    bool gendip(P4x7 p, int emit, int omit, int thrd, double x[2]) {
        double r1[1]; rangen(1, r1);
        double ptdq = (x[0]+x[1]-1)*(1-x[0])*(1-x[1])/(x[0]*x[0]);
        if (ptdq < 0) return false;
        ptdq = sqrt(ptdq);
        double cvec[4], dvec[4];
        if (!gtperp2(ptdq, p, emit, omit, 6, cvec, dvec)) return false;
        double angle = r1[0]*2*PI;
        double ca2 = cos(angle), sa = sin(angle);
        double q[4][2];
        for (int i = 0; i < 4; i++) {
            q[i][0] = x[0]*p[i][omit-1];
            q[i][1] = (1-(1-x[1])/x[0])*p[i][emit-1]
                     + (1-x[0])*(1-x[1])/x[0]*p[i][omit-1]
                     + ca2*cvec[i] + sa*dvec[i];
        }
        for (int i = 0; i < 4; i++) {
            p[i][thrd-1] = p[i][emit-1] + p[i][omit-1] - q[i][0] - q[i][1];
            p[i][omit-1] = q[i][0];
            p[i][emit-1] = q[i][1];
        }
        return true;
    }

    // --------------------------------------------------------
    // Phase space: genthr
    // --------------------------------------------------------
    struct GenResult {
        double weight;
        bool keep;
    };

    std::optional<GenResult> genthr(P4x7 p) {
        double r[4]; rangen(4, r);
        double x1 = 1 - pow(r[0]*r[1], NPOW1);
        if (x1 > 1) return std::nullopt;
        double x2 = 2 - x1 - pow(1-x1, r[2]);
        double x[2] = {x1, x2};
        if (1-x1 < CUTOFF || 1-x2 < CUTOFF || x1+x2-1 < CUTOFF) return std::nullopt;
        bool keep = false;
        if (1-x1 < CUTUP || 1-x2 < CUTUP || x1+x2-1 < CUTUP) keep = true;
        int emit = static_cast<int>(r[3]*2) + 1;
        int omit = 3 - emit;
        if (!gendip(p, emit, omit, 3, x)) return std::nullopt;
        if (static_cast<int>(4*r[3]) % 2 == 1) {
            for (int i = 0; i < 4; i++) std::swap(p[i][emit-1], p[i][2]);
        }
        double emsq = dot(p,5,5);
        return GenResult{HF*emsq/(16*PISQ), keep};
    }

    // --------------------------------------------------------
    // Phase space: genfor
    // --------------------------------------------------------
    std::optional<GenResult> genfor(P4x7 p) {
        double r[6]; rangen(6, r);
        double x1 = 1 - pow(r[0]*r[1], NPOW2);
        if (x1 > 1) return std::nullopt;
        double x2 = 2 - x1 - pow(1-x1, r[2]);
        double x[2] = {x1, x2};
        if (1-x1 < CUTOFF || 1-x2 < CUTOFF || x1+x2-1 < CUTOFF) return std::nullopt;
        int emit = static_cast<int>(r[3]*3) + 1;
        int omit = static_cast<int>(r[4]*2) + 1;
        if (omit == emit) omit = 3;
        if (!gendip(p, emit, omit, 4, x)) return std::nullopt;
        if (r[5] > 0.5) { for (int i = 0; i < 4; i++) std::swap(p[i][2], p[i][3]); }
        double emsq = dot(p,5,5);
        bool keep = false;
        for (int i = 1; i <= 3; i++)
            for (int j = i+1; j <= 4; j++) {
                if (2*dot(p,i,j) < CUTOFF*emsq) return std::nullopt;
                if (2*dot(p,i,j) < CUTUP*emsq) keep = true;
            }
        return GenResult{HF*emsq/(16*PISQ), keep};
    }

    // --------------------------------------------------------
    // Matrix elements
    // --------------------------------------------------------
    double mattwo(const P4x7 p) {
        if (METYPE == 0) return 1.0;
        double emsq = dot(p,5,5);
        double m = 2*(-8*dot(p,1,6)*dot(p,2,6)) + emsq/2*(4*emsq);
        m = m/4/emsq;
        m = m*FPAL2*CA*CQ*4/emsq;
        return m;
    }

    double matthr(const P4x7 p) {
        double emsq = dot(p,5,5);
        double s13 = 2*dot(p,1,3), s23 = 2*dot(p,2,3);
        double e1 = emsq-s23, e2 = emsq-s13;
        if (METYPE == 0) return CF*16*PISQ*(e1*e1+e2*e2)/(emsq*s13*s23);
        double k1=2*dot(p,1,6), k2=2*dot(p,2,6), k3=2*dot(p,3,6);
        double m = CF*16*PISQ/(s13*s23) * (
            2*(2*(k1*k1*s23 + k2*k2*s13 - k1*k2*(e1+e2) - k2*k3*e2 - k3*k1*e1))
            + emsq/2*(4*(e1*e1+e2*e2)));
        m = m/4/emsq;
        m = m*FPAL2*CA*CQ*4/emsq;
        return m;
    }

    double conthr(const P4x7 p, const double v[4], double vv) {
        double emsq = dot(p,5,5), omsq = 1.0/emsq;
        double y1 = 2*dot(p,2,3), y2 = 2*dot(p,1,3);
        if (METYPE == 0) {
            double t = CF*16*PISQ / ((y1*y2)*(y1*y2));
            double vd1 = pvdot(p,v,1), vd2 = pvdot(p,v,2);
            double diff = vd1*y1 - vd2*y2;
            return -t * (2*diff*diff/vv - HF*(y1*y1+y2*y2)*y1*y2*omsq);
        }
        double l1=2*dot(p,1,7), l2=2*dot(p,2,7);
        double dots_fac = 1.0/(vv*(y1+y2)*(y1+y2));
        double cvv = CQ*FPAL2;
        double vd1=pvdot(p,v,1), vd2=pvdot(p,v,2);
        double vd6=pvdot(p,v,6), vd7=pvdot(p,v,7);
        double t = CF*16*PISQ*CA*cvv / ((y1*y2)*(y1*y2));
        double t1 = t*4*(y1*y1*(l2*l2+(emsq-l2)*(emsq-l2)) + y2*y2*(l1*l1+(emsq-l1)*(emsq-l1))
                     + 2*y1*y2*(l1*emsq+l2*emsq-2*l1*l2))*omsq*omsq*dots_fac;
        double t2 = t*4*(y2*(emsq-2*l1)-y1*(emsq-2*l2))*y1*y2*omsq*omsq*dots_fac;
        double t3 = t*8*(y1*y2*omsq)*(y1*y2*omsq)*dots_fac;
        double t4 = t*((emsq-y1-l1-l2)*(emsq-y1-l1-l2)+(emsq-y2-l1-l2)*(emsq-y2-l1-l2))*y1*y2*omsq;
        double diff1 = vd1*y1-vd2*y2;
        double diff2 = vd7*(y2+y1-emsq+l1+l2) - (emsq-l1-l2)*vd6;
        return -t1*diff1*diff1 - t2*2*diff1*diff2 - t3*diff2*diff2 + t4;
    }

    // --------------------------------------------------------
    // 4-parton matrix element (returns struct, no globals)
    // --------------------------------------------------------
    MatForResult matfor(P4x7 p) {
        double emsq = dot(p,5,5);
        double q6[4] = {p[0][5], p[1][5], p[2][5], p[3][5]};
        double a,b,c,dd,ds,e;
        if (METYPE == 0) {
            a = HF*(erta(p,1,2,3,4)+erta(p,2,1,3,4)+erta(p,1,2,4,3)+erta(p,2,1,4,3));
            b = HF*(ertb(p,1,2,3,4)+ertb(p,2,1,3,4)+ertb(p,1,2,4,3)+ertb(p,2,1,4,3));
            c = HF*(ertc(p,1,2,3,4)+ertc(p,2,1,3,4)+ertc(p,1,2,4,3)+ertc(p,2,1,4,3));
            dd = HF*(ertd(p,1,2,3,4)+ertd(p,2,1,4,3)+ertd(p,3,4,1,2)+ertd(p,4,3,2,1));
            ds = HF*HF*(ertd(p,2,1,3,4)+ertd(p,1,2,4,3)+ertd(p,3,4,2,1)+ertd(p,4,3,1,2));
            e = HF*HF*(erte(p,1,2,3,4)+erte(p,2,1,4,3)+erte(p,3,4,1,2)+erte(p,4,3,2,1)
                       +erte(p,2,1,3,4)+erte(p,1,2,4,3)+erte(p,3,4,2,1)+erte(p,4,3,1,2));
        } else {
            a = 2*(leia(p,q6,1,2,3,4)+leia(p,q6,2,1,3,4)+leia(p,q6,1,2,4,3)+leia(p,q6,2,1,4,3))
                + emsq/2*(erta(p,1,2,3,4)+erta(p,2,1,3,4)+erta(p,1,2,4,3)+erta(p,2,1,4,3));
            b = 2*(leib(p,q6,1,2,3,4)+leib(p,q6,2,1,3,4)+leib(p,q6,1,2,4,3)+leib(p,q6,2,1,4,3))
                + emsq/2*(ertb(p,1,2,3,4)+ertb(p,2,1,3,4)+ertb(p,1,2,4,3)+ertb(p,2,1,4,3));
            c = 2*(leic(p,q6,1,2,3,4)+leic(p,q6,2,1,3,4)+leic(p,q6,1,2,4,3)+leic(p,q6,2,1,4,3))
                + emsq/2*(ertc(p,1,2,3,4)+ertc(p,2,1,3,4)+ertc(p,1,2,4,3)+ertc(p,2,1,4,3));
            dd = 2*(leid(p,q6,1,2,3,4)+leid(p,q6,2,1,4,3)+leid(p,q6,3,4,1,2)+leid(p,q6,4,3,2,1))
                + emsq/2*(ertd(p,1,2,3,4)+ertd(p,2,1,4,3)+ertd(p,3,4,1,2)+ertd(p,4,3,2,1));
            ds = 2*(leid(p,q6,2,1,3,4)+leid(p,q6,1,2,4,3)+leid(p,q6,3,4,2,1)+leid(p,q6,4,3,1,2))
                + emsq/2*(ertd(p,2,1,3,4)+ertd(p,1,2,4,3)+ertd(p,3,4,2,1)+ertd(p,4,3,1,2));
            e = 2*(leie(p,q6,1,2,3,4)+leie(p,q6,2,1,4,3)+leie(p,q6,3,4,1,2)+leie(p,q6,4,3,2,1)
                  +leie(p,q6,2,1,3,4)+leie(p,q6,1,2,4,3)+leie(p,q6,3,4,2,1)+leie(p,q6,4,3,1,2))
                + emsq/2*(erte(p,1,2,3,4)+erte(p,2,1,4,3)+erte(p,3,4,1,2)+erte(p,4,3,2,1)
                          +erte(p,2,1,3,4)+erte(p,1,2,4,3)+erte(p,3,4,2,1)+erte(p,4,3,1,2));
            a *= HF; b *= HF; c *= HF; dd *= HF; ds *= HF*HF; e *= HF*HF;
        }
        double cfsub_val = a+b+e;
        double casub_val = c-(b+e)/2;
        double tfsub_val = dd+(ds-HF*dd)*ONF;
        double m = CF*cfsub_val + CA*casub_val + NF*TR*tfsub_val;
        double inv_mcf = 1.0 / (m * CF);
        ColorDecomp col;
        col.cf = cfsub_val * inv_mcf;
        col.ca = casub_val * inv_mcf;
        col.tf = tfsub_val * inv_mcf;
        col.gg = (CF*a + (CF-CA/2)*b + CA*c) / m;
        col.qq = (TR*(dd*HF+ds) + (CF-CA/2)*e) / m;
        col.qp = TR*(NF-1)*dd / m;
        m = m * 256*PI*PI*PI*PI * CF / emsq;
        if (METYPE == 1) m = m * FPAL2*CA*CQ*4/emsq;
        return {m, col};
    }

    // --------------------------------------------------------
    // Virtual corrections
    // --------------------------------------------------------
    double virtwo(const P4x7 p) {
        double m = mattwo(p);
        double v = m*CF*(PISQ-8);
        double sub = CF*(10-PISQ);
        return v + m*sub;
    }

    VirThrResult virthr(P4x7 p) {
        double emsq = dot(p,5,5);
        double y12=2*dot(p,1,2)/emsq, y13=2*dot(p,1,3)/emsq, y23=2*dot(p,2,3)/emsq;
        double l12=log(y12), l13=log(y13), l23=log(y23);
        double m = matthr(p);
        double cftot, catot, tftot=0;
        cftot = m*(HF*PISQ*2-8-l12*l12);
        catot = m*(HF*PISQ+HF*(l12*l12-l13*l13-l23*l23));
        if (METYPE == 1) {
            double q6[4] = {p[0][5], p[1][5], p[2][5], p[3][5]};
            auto vd1 = leiv_func(p, q6, CF, CA);
            double tot = (FPAL2*CA*CQ*4/emsq) * (2*vd1.total);
            double inv = 1.0 / (CF*(CF*vd1.cf_part + CA*vd1.ca_part));
            double cf_frac = vd1.cf_part * inv;
            double ca_frac = vd1.ca_part * inv;
            cftot += CF*cf_frac*tot; catot += CF*ca_frac*tot; tftot += CF*0.0*tot;
            auto vd2 = ertv_func(p, CF, CA);
            tot = (FPAL2*CA*CQ*4/emsq) * (emsq/2*vd2.total);
            double result2 = CF*(CF*vd2.cf_part + CA*vd2.ca_part);
            double inv2 = 1.0 / result2;
            cf_frac = vd2.cf_part * inv2;
            ca_frac = vd2.ca_part * inv2;
            cftot += CF*cf_frac*tot; catot += CF*ca_frac*tot; tftot += CF*0.0*tot;
        } else {
            auto vd = ertv_func(p, CF, CA);
            double result_ert = CF*(CF*vd.cf_part + CA*vd.ca_part);
            double inv = 1.0 / result_ert;
            double cf_frac = vd.cf_part * inv;
            double ca_frac = vd.ca_part * inv;
            double tot = vd.total;
            cftot += CF*cf_frac*tot; catot += CF*ca_frac*tot; tftot += CF*0.0*tot;
        }
        cftot += m*(-HF*PISQ*2+10+l12*l12 - 1.5*(2*l12));
        catot += m*(-HF*PISQ+50.0/9-HF*(l12*l12-l13*l13-l23*l23)
                    -HF*(11.0/6)*(l13+l23)-1.5*(HF*(l13+l23-2*l12)));
        tftot += m*(-16.0/9-HF*(-2.0/3)*(l13+l23));
        double v = CF*cftot + CA*catot + TR*NF*tftot;
        ColorDecomp col;
        col.cf = cftot/(CF*v);
        col.ca = catot/(CF*v);
        col.tf = tftot/(CF*v);
        col.gg = CF*(CF*col.cf+CA*col.ca);
        col.qq = CF*TR*col.tf;
        col.qp = CF*TR*(NF-1)*col.tf;
        return {v, col};
    }

    // --------------------------------------------------------
    // Subtraction: subthr
    // Returns nullopt on skip
    // When compute_s == false, s=0 (perm<0 case)
    // --------------------------------------------------------
    std::optional<SubThrResult> subthr(int perm, const P4x7 p) {
        int ap = abs(perm);
        const int *idx = SUBTHR_IPERM[ap-1];
        int i=idx[0], j=idx[1], k=idx[2];
        int ijf=SUBTHR_IJF[ap-1], kf=SUBTHR_KF[ap-1];
        double emsq = 2*(dot(p,i,j)+dot(p,j,k)+dot(p,k,i));
        if (emsq <= 0) return std::nullopt;
        double den=2.0/emsq;
        double y=dot(p,i,j)*den;
        if (y<=0||y>=1) return std::nullopt;
        double zi=dot(p,i,k)*den;
        if (zi<=0||zi>=1) return std::nullopt;
        double zj=dot(p,j,k)*den;
        if (zj<=0||zj>=1) return std::nullopt;
        double oy=1.0/(1-y), zti=zi*oy;
        SubThrResult res;
        memset(&res, 0, sizeof(res));
        for (int m=0;m<4;m++) {
            res.q[m][ijf-1] = p[m][i-1]+p[m][j-1]-y*oy*p[m][k-1];
            res.q[m][kf-1] = oy*p[m][k-1];
            res.q[m][4]=p[m][4]; res.q[m][5]=p[m][5]; res.q[m][6]=p[m][6];
        }
        res.jac = jactwo(res.q);
        res.jac = res.jac/(4.0*NPOW1*NPOW1*(1-zi)*(1-zj)*pow(y,XPOW1))*(2-zi-zj);
        res.jac /= 2;
        if (perm < 0) { res.s = 0; return res; }
        res.s = mattwo(res.q);
        res.s = CF*res.s*(2/(1-zti*(1-y))-(1+zti));
        res.s = res.s*16*PISQ/(y*emsq);
        return res;
    }

    // --------------------------------------------------------
    // Subtraction: subfor
    // Returns nullopt on skip
    // --------------------------------------------------------
    struct SubForInternalResult {
        P4x7 q{};
        double s = 0;
        double jac = 0;
        bool keep = false;
        ColorDecomp colors;
    };

    std::optional<SubForInternalResult> subfor(int perm, const P4x7 p) {
        int ap = abs(perm);
        const int *idx = SUBFOR_IPERM[ap-1];
        int i=idx[0], j=idx[1], k=idx[2], l=idx[3];
        int ijf=SUBFOR_IJF[ap-1], kf=SUBFOR_KF[ap-1], lf=SUBFOR_LF[ap-1];
        double emsq = 2*(dot(p,i,j)+dot(p,j,k)+dot(p,k,i));
        if (emsq <= 0) return std::nullopt;
        double den=2.0/emsq;
        double y=dot(p,i,j)*den;
        if (y<=0||y>=1) return std::nullopt;
        double zi=dot(p,i,k)*den;
        if (zi<=0||zi>=1) return std::nullopt;
        double zj=dot(p,j,k)*den;
        if (zj<=0||zj>=1) return std::nullopt;
        double oy=1.0/(1-y), zti=zi*oy, ztj=zj*oy;
        SubForInternalResult res;
        memset(&res.q, 0, sizeof(P4x7));
        for (int m=0;m<4;m++) {
            res.q[m][ijf-1]=p[m][i-1]+p[m][j-1]-y*oy*p[m][k-1];
            res.q[m][kf-1]=oy*p[m][k-1];
            res.q[m][lf-1]=p[m][l-1];
            res.q[m][4]=p[m][4]; res.q[m][5]=p[m][5]; res.q[m][6]=p[m][6];
        }
        double qusq=dot(res.q,5,5);
        double ox1=2*dot(res.q,2,3)/qusq, ox2=2*dot(res.q,1,3)/qusq;
        if (ox1<CUTOFF||ox2<CUTOFF||1-ox1-ox2<CUTOFF) return std::nullopt;
        if (ox1<CUTUP||ox2<CUTUP||1-ox1-ox2<CUTUP) res.keep=true;
        // Jacobian
        double jac=0;
        for (int m_perm=1;m_perm<=NPERM3;m_perm++) {
            auto sr = subthr(-m_perm, res.q);
            if (!sr.has_value()) return std::nullopt;
            jac += sr->jac;
        }
        if (ap<=8) jac=jac/(2.0*NPOW2*NPOW2*(1-zi)*pow(y,XPOW2));
        else jac=jac/(4.0*NPOW2*NPOW2*(1-zi)*(1-zj)*pow(y,XPOW2))*(2-zi-zj);
        jac=jac*qusq/emsq;
        jac/=12;
        if (ap>8) jac*=2;
        res.jac=jac;
        if (perm<0) { res.s=0; return res; }
        double s1=0;
        if (perm<=8) {
            s1 = matthr(res.q);
            s1 = s1*(2/(1-zti*(1-y))-(1+zti));
            if (kf==3) s1 *= HF*CA;
            else s1 *= (CF-HF*CA);
            if (perm<=4) { for (int m=0;m<4;m++) { double t=res.q[m][0]; res.q[m][0]=res.q[m][1]; res.q[m][1]=res.q[m][2]; res.q[m][2]=t; } }
            else { for (int m=0;m<4;m++) std::swap(res.q[m][1],res.q[m][2]); }
        }
        double den_val=1.0/(y*emsq);
        double s2 = matthr(res.q);
        double v[4];
        for (int m=0;m<4;m++) v[m]=zti*p[m][i-1]-ztj*p[m][j-1];
        double vv=-zti*ztj*y*emsq;
        double s3=conthr(res.q,v,vv);
        s3=4*zti*ztj*s3;
        if (perm<=8) {
            s2=s2-s3;
            if ((perm-1)%4<=1) s2=s2*HF*TR*(NF-HF)*2;
            else s2=s2*HF*TR;
        } else {
            s2=s2*(2/(1-zti*(1-y))+2/(1-ztj*(1-y))-4)+s3;
            s2=s2*HF*CA;
        }
        s1/=2;
        if (perm<=8) s2/=4; else s2/=2;
        res.s = (s1+s2)*16*PISQ*den_val;
        ColorDecomp col;
        if (perm<=8) {
            col.ca=s1/(s1+s2);
            col.tf=(1-col.ca)/(TR*CF)*ONF;
            if (kf==3) { col.cf=0; col.ca=col.ca/(CA*CF); }
            else { col.cf=col.ca/((CF-CA/2)*CF); col.ca=col.ca/((CA-2*CF)*CF); }
        } else {
            col.ca=1.0/(CA*CF); col.cf=0; col.tf=0;
        }
        res.colors = col;
        return res;
    }

    // --------------------------------------------------------
    // Observables: inline thrust+HJM computation
    // --------------------------------------------------------
    void demo(int n, int na, int itype, const P4x7 p, double weight, const ColorDecomp& col) {
        if (n == 0) {
            for (int i = 0; i < 12; i++) { csum[i] += cs[i]; csqr[i] += cs[i]*cs[i]; cs[i] = 0; }
            return;
        }
        double ors = sqrt(1.0 / dot(p,5,5));
        if (na == 0) cs[0] += weight;
        if (na == 1) cs[1] += weight;
        if (n < 3) return;
        int ordr = 20 - 10*na;
        double t_val, rho;
        double s_val = dot(p,5,5);
        if (n == 4) {
            double tmax = 0;
            int bsign[4] = {0,0,0,0};
            for (int kk = 2; kk <= n; kk++) for (int jj = 1; jj < kk; jj++) {
                double ta[3] = {p[1][jj-1]*p[2][kk-1]-p[2][jj-1]*p[1][kk-1],
                                p[2][jj-1]*p[0][kk-1]-p[0][jj-1]*p[2][kk-1],
                                p[0][jj-1]*p[1][kk-1]-p[1][jj-1]*p[0][kk-1]};
                double pt[3] = {0,0,0};
                int csign[4] = {0,0,0,0};
                for (int ii = 1; ii <= n; ii++) if (ii != jj && ii != kk) {
                    double dp = p[0][ii-1]*ta[0]+p[1][ii-1]*ta[1]+p[2][ii-1]*ta[2];
                    if (dp >= 0) { pt[0]+=p[0][ii-1]; pt[1]+=p[1][ii-1]; pt[2]+=p[2][ii-1]; csign[ii-1]=1; }
                    else { pt[0]-=p[0][ii-1]; pt[1]-=p[1][ii-1]; pt[2]-=p[2][ii-1]; csign[ii-1]=-1; }
                }
                for (int combo = 0; combo < 4; combo++) {
                    int sj = (combo<2) ? 1 : -1, sk = (combo%2==0) ? 1 : -1;
                    double pc[3] = {pt[0]+sj*p[0][jj-1]+sk*p[0][kk-1],
                                    pt[1]+sj*p[1][jj-1]+sk*p[1][kk-1],
                                    pt[2]+sj*p[2][jj-1]+sk*p[2][kk-1]};
                    double tl = pc[0]*pc[0]+pc[1]*pc[1]+pc[2]*pc[2];
                    if (tl > tmax) {
                        tmax = tl;
                        for (int ii = 0; ii < n; ii++) bsign[ii] = csign[ii];
                        bsign[jj-1] = sj; bsign[kk-1] = sk;
                    }
                }
            }
            t_val = sqrt(tmax)*sqrt(1.0/s_val);
            double m1sq = 0, m2sq = 0;
            for (int ii = 0; ii < n; ii++) for (int jj = ii+1; jj < n; jj++) {
                if (bsign[ii] >= 0 && bsign[jj] >= 0) m1sq += 2*dot(p,ii+1,jj+1);
                else if (bsign[ii] < 0 && bsign[jj] < 0) m2sq += 2*dot(p,ii+1,jj+1);
            }
            rho = std::max(m1sq, m2sq) / s_val;
        } else {
            double e1 = dot(p,1,5)*ors, e2 = dot(p,2,5)*ors, e3 = dot(p,3,5)*ors;
            t_val = std::max({e1,e2,e3})*ors*2;
            rho = 1 - t_val;
        }
        hist[1+ordr].fill(t_val, (1-t_val)*weight*100);
        hist[2+ordr].fill(t_val, (1-t_val)*weight*col.cf*100);
        hist[3+ordr].fill(t_val, (1-t_val)*weight*col.ca*100);
        hist[4+ordr].fill(t_val, (1-t_val)*weight*col.tf*100);
        hist[5+ordr].fill(t_val, weight*100);
        hist[6+ordr].fill(t_val, weight*col.cf*100);
        hist[7+ordr].fill(t_val, weight*col.ca*100);
        hist[8+ordr].fill(t_val, weight*col.tf*100);
        hist[9+ordr].fill(t_val, (1-t_val)*weight*100);
        if (ordr == 10) hist[30].fill(rho, rho*weight*100);
        if (ordr == 10) { hist[50].fill(rho, rho*weight*col.cf*100); hist[51].fill(rho, rho*weight*col.ca*100); hist[52].fill(rho, rho*weight*col.tf*100); }
        if (ordr == 0) hist[20].fill(rho, rho*weight*100);
        if (ordr == 0) { hist[40].fill(rho, rho*weight*col.cf*100); hist[41].fill(rho, rho*weight*col.ca*100); hist[42].fill(rho, rho*weight*col.tf*100); }
        double cp = calccp(p, n);
        if (ordr == 10) hist[31].fill(cp, cp*weight*100);
        if (ordr == 10) { hist[53].fill(cp, cp*weight*col.cf*100); hist[54].fill(cp, cp*weight*col.ca*100); hist[55].fill(cp, cp*weight*col.tf*100); }
        if (ordr == 0) hist[21].fill(cp, cp*weight*100);
        if (ordr == 0) { hist[43].fill(cp, cp*weight*col.cf*100); hist[44].fill(cp, cp*weight*col.ca*100); hist[45].fill(cp, cp*weight*col.tf*100); }
        if (ordr == 0) {
            cs[2] += (1-t_val)*weight; cs[3] += (1-t_val)*weight*col.cf;
            cs[4] += (1-t_val)*weight*col.ca; cs[5] += (1-t_val)*weight*col.tf;
            cs[6] += weight; cs[7] += weight*col.cf; cs[8] += weight*col.ca; cs[9] += weight*col.tf;
            cs[10] += weight;
        }
    }

    // --------------------------------------------------------
    // Initialization
    // --------------------------------------------------------
    void init_histograms(int nb) {
        csum.fill(0); csqr.fill(0); cs.fill(0);
        auto hbook = [&](int id, const char* name, int nbin, double xmin, double xmax) {
            hist[id] = Histogram(name, nbin, xmin, xmax);
        };
        for (int i = 1; i <= 4; i++) { hbook(i,"(1-T)",nb,0.5,1.0); hbook(i+10,"(1-T)",nb,0.5,1.0); }
        for (int i = 5; i <= 8; i++) { hbook(i,"T",nb,0.5,1.0); hbook(i+10,"T",nb,0.5,1.0); }
        hbook(9,"(1-T) HI-RES",nb,0.9,1.0); hbook(19,"(1-T) HI-RES",nb,0.9,1.0);
        hbook(20,"RHO (HJM)",nb,0.0,0.5); hbook(30,"RHO (HJM)",nb,0.0,0.5);
        hbook(21,"C-PARAMETER",nb,0.0,1.0); hbook(31,"C-PARAMETER",nb,0.0,1.0);
        hbook(40,"HJM CF",nb,0.0,0.5); hbook(41,"HJM CA",nb,0.0,0.5); hbook(42,"HJM TR",nb,0.0,0.5);
        hbook(50,"HJM CF NLO",nb,0.0,0.5); hbook(51,"HJM CA NLO",nb,0.0,0.5); hbook(52,"HJM TR NLO",nb,0.0,0.5);
        hbook(43,"CP CF",nb,0.0,1.0); hbook(44,"CP CA",nb,0.0,1.0); hbook(45,"CP TR",nb,0.0,1.0);
        hbook(53,"CP CF NLO",nb,0.0,1.0); hbook(54,"CP CA NLO",nb,0.0,1.0); hbook(55,"CP TR NLO",nb,0.0,1.0);
    }

    void finalize(int nev) {
        double sf = csum[0];
        if (sf != 0) {
            for (int i = 1; i <= 9; i++) { hist[i].scale(1.0/sf); hist[10+i].scale(1.0/sf); }
            hist[20].scale(1.0/sf); hist[30].scale(1.0/sf);
            hist[21].scale(1.0/sf); hist[31].scale(1.0/sf);
            for (int id : {40,41,42,50,51,52,43,44,45,53,54,55}) hist[id].scale(1.0/sf);
            for (int i = 0; i < 11; i++) { csum[i+1] /= sf; csqr[i+1] /= (sf*sf); }
        }
        const char* names[] = {"sigma_0","sigma_1","(1-T) ALL","(1-T) CF","(1-T) CA","(1-T) TR",
                               "T ALL","T CF","T CA","T TR","(1-T) HI-RES","T HI-RES"};
        printf("\nResults:\n");
        for (int i = 0; i < 12; i++) {
            double sqr_val = csqr[i] - csum[i]*csum[i]/nev;
            double err = (sqr_val >= 0 ? 1 : -1) * sqrt(fabs(sqr_val));
            printf("  %-20s %15.5f    +-  %15.5f\n", names[i], csum[i], err);
        }
    }

    // --------------------------------------------------------
    // Main run
    // --------------------------------------------------------
    void run(int nev, double em, int nfl) {
        // Setup physics constants
        CA = 3; CF = (CA*CA-1)/(2*CA); TR = HF;
        NF = nfl; ONF = (NF != 0) ? 1.0/NF : 1.0;
        int nd = (NF+1)/2, nu = NF/2;
        double qd = -1.0/3, qu = qd + 1;
        CQ = nd*qd*qd + nu*qu*qu;
        double aem = 1.0/128;
        FPAL2 = pow(4*PI*aem, 2);
        CUTOFF = 1e-12; CUTUP = 1.0;
        METYPE = 1;
        NRM = (METYPE == 1) ? 389385.0 : 16*PI*em*em;
        NPOW1 = 2; NPOW2 = 2;
        XPOW1 = 1 - 1.0/NPOW1; XPOW2 = 1 - 1.0/NPOW2;
        COSP = 1; COSM = 1; COSZ = 0;

        printf("\n This is EVENT2, a program for calculating jet quantities\n");
        printf(" in e+e- annihilation to next-to-leading order in alpha_s\n");
        printf(" If you use this program, please reference:\n");
        printf(" S.Catani & M.H.Seymour, Phys. Lett. B378 (1996) 287.\n");
        printf("\n Written by Mike Seymour, January 1996\n");
        printf(" Version 0.3, November 1997\n");
        printf(" C++ modern rewrite 2025\n\n");
        printf(" NEV= %10d\n", nev);

        init_histograms(100);
        P4x7 p;

        auto t_start = std::chrono::high_resolution_clock::now();

        for (int iev = 1; iev <= nev; iev++) {
            if (iev % 10000 == 0) { printf("  Event %d/%d\r", iev, nev); fflush(stdout); }

            ColorDecomp col_default;
            col_default.cf = 1; col_default.ca = 0; col_default.tf = 0;
            col_default.gg = 0; col_default.qq = 0; col_default.qp = 0;

            // 2-parton
            auto wtwo_opt = gentwo(em, p);
            if (!wtwo_opt) { demo(0,0,0,p,0,col_default); continue; }
            double wtwo = *wtwo_opt;
            double jtwo = jactwo(p);
            double mtwo_val = mattwo(p);
            double weight = NRM * mtwo_val * wtwo / jtwo / nev;
            demo(2, 0, 0, p, weight, col_default);

            if (CUTUP >= 1) {
                double vtwo_val = virtwo(p);
                weight = NRM * vtwo_val * wtwo / jtwo / nev;
                demo(2, 1, 2, p, weight, col_default);
            }

            // 3-parton
            auto thr_opt = genthr(p);
            if (!thr_opt) { demo(0,0,0,p,0,col_default); continue; }
            auto [wthr, keep3] = *thr_opt;

            double jthr = 0;
            P4x7 q3[NPERM3]; double sthr[NPERM3];
            bool sub3_ok = true;
            for (int j = 0; j < NPERM3; j++) {
                auto sr = subthr(j+1, p);
                if (!sr) { sub3_ok = false; break; }
                pcopy(q3[j], sr->q); sthr[j] = sr->s; jthr += sr->jac;
            }
            if (!sub3_ok) { demo(0,0,0,p,0,col_default); continue; }

            if (keep3) {
                double mthr_val = matthr(p);
                weight = NRM * mthr_val * wtwo * wthr / jthr / nev;
                col_default.cf = 1; col_default.ca = 0; col_default.tf = 0;
                demo(3, 1, 0, p, weight, col_default);
                for (int j = 0; j < NPERM3; j++) {
                    ColorDecomp col_sub;
                    col_sub.cf = 1; col_sub.ca = 0; col_sub.tf = 0;
                    weight = -NRM * sthr[j] * wtwo * wthr / jthr / nev;
                    demo(2, 1, 1, q3[j], weight, col_sub);
                }
                auto vres = virthr(p);
                weight = NRM * vres.v * wtwo * wthr / jthr / nev;
                demo(3, 2, 2, p, weight, vres.colors);
            }

            // 4-parton
            auto for_opt = genfor(p);
            if (!for_opt) { demo(0,0,0,p,0,col_default); continue; }
            auto [wfor, keep4_gen] = *for_opt;
            bool keep4 = keep4_gen;

            double jfor = 0;
            P4x7 q4[NPERM4]; double sfor_arr[NPERM4];
            ColorDecomp subs_col[NPERM4];
            bool sub4_ok = true;
            for (int j = 0; j < NPERM4; j++) {
                auto sr = subfor(j+1, p);
                if (!sr) { sub4_ok = false; break; }
                pcopy(q4[j], sr->q); sfor_arr[j] = sr->s; jfor += sr->jac;
                subs_col[j] = sr->colors;
                if (sr->keep) keep4 = true;
            }
            if (!sub4_ok) { demo(0,0,0,p,0,col_default); continue; }

            if (keep4) {
                auto mfres = matfor(p);
                weight = NRM * mfres.m * wtwo * wthr * wfor / jfor / nev;
                demo(4, 2, 0, p, weight, mfres.colors);
                for (int j = 0; j < NPERM4; j++) {
                    weight = -NRM * sfor_arr[j] * wtwo * wthr * wfor / jfor / nev;
                    demo(3, 2, 1, q4[j], weight, subs_col[j]);
                }
            }
            demo(0, 0, 0, p, 0, col_default);
        }

        auto t_end = std::chrono::high_resolution_clock::now();
        double elapsed = std::chrono::duration<double>(t_end - t_start).count();

        printf("  Event %d/%d\n", nev, nev);
        finalize(nev);

        std::filesystem::create_directories("data");
        for (int id : {1,2,3,4,5,9,20,21,40,41,42,43,44,45}) {
            char fn[64]; snprintf(fn, 64, "data/cpp_histogram_%d.dat", id);
            hist[id].write(fn);
        }
        for (int id : {11,12,13,14,15,19,30,31,50,51,52,53,54,55}) {
            char fn[64]; snprintf(fn, 64, "data/cpp_histogram_%d.dat", id);
            hist[id].write(fn);
        }

        printf("\n  Elapsed time: %.3f seconds\n", elapsed);
    }
};

// ============================================================
// Main
// ============================================================
int main(int argc, char* argv[]) {
    int nev = 1000000;
    if (argc > 1) nev = atoi(argv[1]);

    Event2 evt;
    std::random_device rd;
    evt.rng_engine.seed(rd());
    evt.run(nev, 91.1876, 5);
    return 0;
}
