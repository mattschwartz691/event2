// EVENT2 - NLO QCD e+e- annihilation event generator
// C++ port of thrust.f by M.H. Seymour
// Catani-Seymour dipole subtraction method
// Reference: S.Catani & M.H.Seymour, Phys. Lett. B378 (1996) 287.
// Compile: g++ -O2 -std=c++17 -o thrust_cpp thrust.cpp

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <algorithm>
#include <fstream>
#include <string>
#include <map>
#include <filesystem>

// ============================================================
// Global constants
// ============================================================
static const double PI = M_PI;
static const double PISQ = PI*PI;
static const double HF = 0.5;
static double CA = 3.0;
static double CF = 4.0/3.0;
static double TR = 0.5;
static double CUTOFF = 1e-12;
static double CUTUP = 1.0;
static int METYPE = 1;
static int NF = 5;
static double ONF = 0.2;
static int NPOW1 = 2, NPOW2 = 2;
static double XPOW1 = 0.5, XPOW2 = 0.5;
static double COSP = 1.0, COSM = 1.0, COSZ = 0.0;
static double CQ = 0.0;
static double FPAL2 = 0.0;
static double NRM = 0.0;
static double CFSUB=0, CASUB=0, TFSUB=0, GGSUB=0, QQSUB=0, QPSUB=0;
static const int NPERM3 = 2;
static const int NPERM4 = 10;

// ============================================================
// Random number generator
// ============================================================
static std::mt19937_64 rng_engine;
static std::uniform_real_distribution<double> rng_dist(0.0, 1.0);
static inline double rng() { return rng_dist(rng_engine); }
static void rangen(int n, double* r) { for(int i=0;i<n;i++) r[i]=rng(); }

// ============================================================
// SkipEvent mechanism
// ============================================================
static bool skip_event = false;
#define SKIP_EVENT() do { skip_event = true; return; } while(0)
#define SKIP_EVENT_R(val) do { skip_event = true; return val; } while(0)
#define CHECK_SKIP() do { if(skip_event) return; } while(0)
#define CHECK_SKIP_R(val) do { if(skip_event) return val; } while(0)

// ============================================================
// Minkowski dot product (1-based indices like Python/Fortran)
// ============================================================
typedef double P4x7[4][7];

static inline double dot(const P4x7 p, int i, int j) {
    return p[3][i-1]*p[3][j-1] - p[2][i-1]*p[2][j-1]
         - p[1][i-1]*p[1][j-1] - p[0][i-1]*p[0][j-1];
}
static inline double vdot_vec(const P4x7 p, const double v[4], int i) {
    return p[3][i-1]*v[3] - p[2][i-1]*v[2] - p[1][i-1]*v[1] - p[0][i-1]*v[0];
}
static inline double pkdot(const P4x7 p, const double q[4], int idx) {
    return p[3][idx-1]*q[3] - p[2][idx-1]*q[2] - p[1][idx-1]*q[1] - p[0][idx-1]*q[0];
}

// ============================================================
// Epsilon tensors
// ============================================================
static double eps3(int i, const double a[3], const double b[3]) {
    // i is 1-based (1,2,3)
    int s[] = {1, -1, 1};
    double aa[2], bb[2];
    int j = 1, cnt = 0;
    for(int k=0; k<2; k++) {
        if(i == j) j++;
        aa[k] = a[j-1]; bb[k] = b[j-1];
        j++;
    }
    return s[i-1] * (aa[0]*bb[1] - aa[1]*bb[0]);
}

static double eps4(int i, const double a[4], const double b[4], const double c[4]) {
    // i is 1-based (1..4)
    int s[] = {1, -1, 1, 1};
    double aa[3], bb[3], cc[3];
    int j = 1;
    for(int k=0; k<3; k++) {
        if(i == j) j++;
        aa[k] = a[j-1]; bb[k] = b[j-1]; cc[k] = c[j-1];
        j++;
    }
    double result = 0.0;
    for(int jj=0; jj<3; jj++)
        result += cc[jj] * eps3(jj+1, aa, bb);
    return s[i-1] * result;
}

// ============================================================
// Dilogarithm
// ============================================================
static double dilog(double x) {
    if(x == 1.0) return PISQ/6;
    if(x == 0.0) return 0.0;
    if(x > 1.0) return PISQ/3 - 0.5*log(x)*log(x) - dilog(1.0/x);
    if(x < -1.0) return -PISQ/6 - 0.5*log(-x)*log(-x) - dilog(1.0/x);
    if(x < 0) return -dilog(-x/(1-x)) - 0.5*log(1-x)*log(1-x);
    if(x > 0.5) return PISQ/6 - log(x)*log(1-x) - dilog(1-x);
    double result = 0.0, xn = 1.0;
    for(int n=1; n<50; n++) { xn *= x; result += xn/(n*(double)n); }
    return result;
}

// ============================================================
// Phase space generation
// ============================================================
static void pcopy(P4x7 dst, const P4x7 src) { memcpy(dst, src, sizeof(P4x7)); }

static double gentwo(double em, P4x7 p) {
    double r[5]; rangen(5, r);
    double e = em/2;
    double tot = 4*COSP + 4*COSM + 3*COSZ;
    double c;
    if(r[0]*tot < 4*COSP) c = 2*std::max({r[1],r[2],r[3]}) - 1;
    else if(r[0]*tot < 4*COSP + 4*COSM) c = 2*std::min({r[1],r[2],r[3]}) - 1;
    else c = 2*r[1] - 1;
    double s = 1 - c*c;
    if(s < 0) SKIP_EVENT_R(0.0);
    s = sqrt(s);
    double a = 2*PI*r[4];
    double ca2 = cos(a), sa = sin(a);
    p[0][0]= e*ca2*s; p[1][0]= e*sa*s; p[2][0]= e*c; p[3][0]=e;
    p[0][1]=-e*ca2*s; p[1][1]=-e*sa*s; p[2][1]=-e*c; p[3][1]=e;
    p[0][4]=0; p[1][4]=0; p[2][4]=0;  p[3][4]=2*e;
    p[0][5]=0; p[1][5]=0; p[2][5]=e;  p[3][5]=e;
    p[0][6]=0; p[1][6]=0; p[2][6]=-e; p[3][6]=e;
    return 1.0/(16*PI*em*em);
}

static void gtperp2(double ptdq, P4x7 p, int i, int j, int k, double cvec[4], double dvec[4]) {
    double dij = dot(p,i,j), dik = dot(p,i,k), djk = dot(p,j,k);
    if(dik <= 0 || djk <= 0) SKIP_EVENT();
    double ptf = ptdq / sqrt(dik*djk);
    for(int l=0; l<4; l++)
        cvec[l] = ptf * (dij*p[l][k-1] - djk*p[l][i-1] - dik*p[l][j-1]);
    // Extract columns as contiguous arrays
    double pi[4], pj[4];
    for(int l=0;l<4;l++) { pi[l]=p[l][i-1]; pj[l]=p[l][j-1]; }
    for(int l=0; l<4; l++)
        dvec[l] = eps4(l+1, pi, pj, cvec) / dij;
}

static void gendip(P4x7 p, int emit, int omit, int thrd, double x[2]) {
    double r1[1]; rangen(1, r1);
    double ptdq = (x[0]+x[1]-1)*(1-x[0])*(1-x[1])/(x[0]*x[0]);
    if(ptdq < 0) SKIP_EVENT();
    ptdq = sqrt(ptdq);
    double cvec[4], dvec[4];
    gtperp2(ptdq, p, emit, omit, 6, cvec, dvec);
    CHECK_SKIP();
    double angle = r1[0]*2*PI;
    double ca2 = cos(angle), sa = sin(angle);
    double q[4][2];
    for(int i=0;i<4;i++) {
        q[i][0] = x[0]*p[i][omit-1];
        q[i][1] = (1-(1-x[1])/x[0])*p[i][emit-1]
                 + (1-x[0])*(1-x[1])/x[0]*p[i][omit-1]
                 + ca2*cvec[i] + sa*dvec[i];
    }
    for(int i=0;i<4;i++) {
        p[i][thrd-1] = p[i][emit-1] + p[i][omit-1] - q[i][0] - q[i][1];
        p[i][omit-1] = q[i][0];
        p[i][emit-1] = q[i][1];
    }
}

static double genthr(P4x7 p, bool &keep) {
    keep = false;
    double r[4]; rangen(4, r);
    double x1 = 1 - pow(r[0]*r[1], NPOW1);
    if(x1 > 1) SKIP_EVENT_R(0.0);
    double x2 = 2 - x1 - pow(1-x1, r[2]);
    double x[2] = {x1, x2};
    if(1-x1 < CUTOFF || 1-x2 < CUTOFF || x1+x2-1 < CUTOFF) SKIP_EVENT_R(0.0);
    if(1-x1 < CUTUP || 1-x2 < CUTUP || x1+x2-1 < CUTUP) keep = true;
    int emit = (int)(r[3]*2) + 1;
    int omit = 3 - emit;
    gendip(p, emit, omit, 3, x);
    CHECK_SKIP_R(0.0);
    if((int)(4*r[3]) % 2 == 1) {
        for(int i=0;i<4;i++) std::swap(p[i][emit-1], p[i][2]);
    }
    double emsq = dot(p,5,5);
    return HF*emsq/(16*PISQ);
}

static double genfor(P4x7 p, bool &keep) {
    keep = false;
    double r[6]; rangen(6, r);
    double x1 = 1 - pow(r[0]*r[1], NPOW2);
    if(x1 > 1) SKIP_EVENT_R(0.0);
    double x2 = 2 - x1 - pow(1-x1, r[2]);
    double x[2] = {x1, x2};
    if(1-x1 < CUTOFF || 1-x2 < CUTOFF || x1+x2-1 < CUTOFF) SKIP_EVENT_R(0.0);
    int emit = (int)(r[3]*3) + 1;
    int omit = (int)(r[4]*2) + 1;
    if(omit == emit) omit = 3;
    gendip(p, emit, omit, 4, x);
    CHECK_SKIP_R(0.0);
    if(r[5] > 0.5) { for(int i=0;i<4;i++) std::swap(p[i][2], p[i][3]); }
    double emsq = dot(p,5,5);
    for(int i=1;i<=3;i++) for(int j=i+1;j<=4;j++) {
        if(2*dot(p,i,j) < CUTOFF*emsq) SKIP_EVENT_R(0.0);
        if(2*dot(p,i,j) < CUTUP*emsq) keep = true;
    }
    return HF*emsq/(16*PISQ);
}

// ============================================================
// Jacobian
// ============================================================
static double jactwo(const P4x7 p) {
    double cp = dot(p,1,7)*dot(p,5,5) / (dot(p,1,5)*dot(p,7,5));
    double cm = dot(p,1,6)*dot(p,5,5) / (dot(p,1,5)*dot(p,6,5));
    return (COSZ + COSP*cp*cp + COSM*cm*cm)*3 / (3*COSZ + 4*COSP + 4*COSM);
}

// ============================================================
// Matrix elements
// ============================================================
static double mattwo(const P4x7 p) {
    if(METYPE == 0) return 1.0;
    double emsq = dot(p,5,5);
    double m = 2*(-8*dot(p,1,6)*dot(p,2,6)) + emsq/2*(4*emsq);
    m = m/4/emsq;
    m = m*FPAL2*CA*CQ*4/emsq;
    return m;
}

static double matthr(const P4x7 p) {
    double emsq = dot(p,5,5);
    double s13 = 2*dot(p,1,3), s23 = 2*dot(p,2,3);
    double e1 = emsq-s23, e2 = emsq-s13;
    if(METYPE == 0) return CF*16*PISQ*(e1*e1+e2*e2)/(emsq*s13*s23);
    double k1=2*dot(p,1,6), k2=2*dot(p,2,6), k3=2*dot(p,3,6);
    double m = CF*16*PISQ/(s13*s23) * (
        2*(2*(k1*k1*s23 + k2*k2*s13 - k1*k2*(e1+e2) - k2*k3*e2 - k3*k1*e1))
        + emsq/2*(4*(e1*e1+e2*e2)));
    m = m/4/emsq;
    m = m*FPAL2*CA*CQ*4/emsq;
    return m;
}

static double conthr(const P4x7 p, const double v[4], double vv) {
    double emsq = dot(p,5,5), omsq = 1.0/emsq;
    double y1 = 2*dot(p,2,3), y2 = 2*dot(p,1,3);
    if(METYPE == 0) {
        double t = CF*16*PISQ / ((y1*y2)*(y1*y2));
        double vd1 = vdot_vec(p,v,1), vd2 = vdot_vec(p,v,2);
        double diff = vd1*y1 - vd2*y2;
        return -t * (2*diff*diff/vv - HF*(y1*y1+y2*y2)*y1*y2*omsq);
    }
    // METYPE == 1
    double l1=2*dot(p,1,7), l2=2*dot(p,2,7);
    double dots_fac = 1.0/(vv*(y1+y2)*(y1+y2));
    double cvv = CQ*FPAL2;
    double vd1=vdot_vec(p,v,1), vd2=vdot_vec(p,v,2);
    double vd6=vdot_vec(p,v,6), vd7=vdot_vec(p,v,7);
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

// ============================================================
// ERT functions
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
    // 4th term: SUBTRACT
    result -= (s12*SQ(s34) - 2*s14*s24*s34 - 2*s13*s24*s34 - s14*s23*s34
                + s13*s23*s34 + s12*s14*s34 + 2*s12*s13*s34 - 2*SQ(s14)*s24
                - 4*s13*s14*s24 - 4*SQ(s13)*s24 - SQ(s14)*s23 - SQ(s13)*s23
                + s12*s13*s14 - s12*SQ(s13)) / (2*s13*s34*SQ(s134));
    // 5th term: ADD (not subtract!)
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
// LEI functions
// ============================================================
static double leia(const P4x7 p, const double q[4], int i, int j, int k, int l) {
    double p12=2*dot(p,i,j), p13=2*dot(p,i,k), p14=2*dot(p,i,l);
    double p23=2*dot(p,j,k), p24=2*dot(p,j,l), p34=2*dot(p,k,l);
    double p15=p23+p24+p34, p25=p13+p14+p34;
    double q2=p12+p13+p14+p23+p24+p34;
    double p1k=pkdot(p,q,i), p2k=pkdot(p,q,j), p3k=pkdot(p,q,k), p4k=pkdot(p,q,l);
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
    double p1k=pkdot(p,q,i), p2k=pkdot(p,q,j), p3k=pkdot(p,q,k), p4k=pkdot(p,q,l);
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
    double p1k=pkdot(p,q,i), p2k=pkdot(p,q,j), p3k=pkdot(p,q,k), p4k=pkdot(p,q,l);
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
    double p1k=pkdot(p,q,i), p2k=pkdot(p,q,j), p3k=pkdot(p,q,k), p4k=pkdot(p,q,l);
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
    double p1k=pkdot(p,q,i), p2k=pkdot(p,q,j), p3k=pkdot(p,q,k), p4k=pkdot(p,q,l);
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
// 4-parton matrix element
// ============================================================
static double matfor(P4x7 p) {
    double emsq = dot(p,5,5);
    double q6[4] = {p[0][5], p[1][5], p[2][5], p[3][5]};
    double a,b,c,dd,ds,e;
    if(METYPE == 0) {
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
    CFSUB = a+b+e;
    CASUB = c-(b+e)/2;
    TFSUB = dd+(ds-HF*dd)*ONF;
    double m = CF*CFSUB + CA*CASUB + NF*TR*TFSUB;
    CFSUB /= (m*CF); CASUB /= (m*CF); TFSUB /= (m*CF);
    GGSUB = (CF*a + (CF-CA/2)*b + CA*c) / m;
    QQSUB = (TR*(dd*HF+ds) + (CF-CA/2)*e) / m;
    QPSUB = TR*(NF-1)*dd / m;
    m = m * 256*PI*PI*PI*PI * CF / emsq;
    if(METYPE == 1) m = m * FPAL2*CA*CQ*4/emsq;
    return m;
}

// ============================================================
// Virtual corrections
// ============================================================
static double rfunc(double x, double y) {
    return log(x)*log(y) - log(x)*log(1-x) - log(y)*log(1-y) + PISQ/6 - dilog(x) - dilog(y);
}

static double virtwo(const P4x7 p) {
    double m = mattwo(p);
    double v = m*CF*(PISQ-8);
    double sub = CF*(10-PISQ);
    return v + m*sub;
}

static double ertv_func(const P4x7 p) {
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
    TFSUB = 0.0;
    double result = CF*(CF*cf_part + CA*ca_part);
    CFSUB = cf_part/result;
    CASUB = ca_part/result;
    return 16*PISQ/emsq * result;
}

static double leiv_func(const P4x7 p, const double kv[4]) {
    double emsq = dot(p,5,5);
    double y12=2*dot(p,1,2)/emsq, y13=2*dot(p,1,3)/emsq, y23=2*dot(p,2,3)/emsq;
    double l12=log(y12), l13=log(y13), l23=log(y23);
    double p1k=pkdot(p,kv,1), p2k=pkdot(p,kv,2), p3k=pkdot(p,kv,3);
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
    TFSUB = 0.0;
    double result = CF*(CF*cf_tot + CA*ca_tot);
    CFSUB = cf_tot/result;
    CASUB = ca_tot/result;
    return 16*PISQ*result;
}

static double virthr(P4x7 p) {
    double emsq = dot(p,5,5);
    double y12=2*dot(p,1,2)/emsq, y13=2*dot(p,1,3)/emsq, y23=2*dot(p,2,3)/emsq;
    double l12=log(y12), l13=log(y13), l23=log(y23);
    double m = matthr(p);
    double cftot, catot, tftot=0;
    cftot = m*(HF*PISQ*2-8-l12*l12);
    catot = m*(HF*PISQ+HF*(l12*l12-l13*l13-l23*l23));
    if(METYPE == 1) {
        double q6[4]={p[0][5],p[1][5],p[2][5],p[3][5]};
        double tot = (FPAL2*CA*CQ*4/emsq) * (2*leiv_func(p,q6));
        cftot += CF*CFSUB*tot; catot += CF*CASUB*tot; tftot += CF*TFSUB*tot;
        tot = (FPAL2*CA*CQ*4/emsq) * (emsq/2*ertv_func(p));
        cftot += CF*CFSUB*tot; catot += CF*CASUB*tot; tftot += CF*TFSUB*tot;
    } else {
        double tot = ertv_func(p);
        cftot += CF*CFSUB*tot; catot += CF*CASUB*tot; tftot += CF*TFSUB*tot;
    }
    cftot += m*(-HF*PISQ*2+10+l12*l12 - 1.5*(2*l12));
    catot += m*(-HF*PISQ+50.0/9-HF*(l12*l12-l13*l13-l23*l23)
                -HF*(11.0/6)*(l13+l23)-1.5*(HF*(l13+l23-2*l12)));
    tftot += m*(-16.0/9-HF*(-2.0/3)*(l13+l23));
    double v = CF*cftot + CA*catot + TR*NF*tftot;
    CFSUB=cftot/(CF*v); CASUB=catot/(CF*v); TFSUB=tftot/(CF*v);
    GGSUB=CF*(CF*CFSUB+CA*CASUB);
    QQSUB=CF*TR*TFSUB;
    QPSUB=CF*TR*(NF-1)*TFSUB;
    return v;
}

// ============================================================
// Subtraction terms
// ============================================================
static const int SUBTHR_IPERM[2][3] = {{1,3,2},{2,3,1}};
static const int SUBTHR_IJF[2] = {1,2};
static const int SUBTHR_KF[2] = {2,1};

struct SubResult { P4x7 q; double s, jac; };

static SubResult subthr(int perm, const P4x7 p) {
    SubResult res; memset(&res, 0, sizeof(res));
    int ap = abs(perm);
    const int *idx = SUBTHR_IPERM[ap-1];
    int i=idx[0], j=idx[1], k=idx[2];
    int ijf=SUBTHR_IJF[ap-1], kf=SUBTHR_KF[ap-1];
    double emsq = 2*(dot(p,i,j)+dot(p,j,k)+dot(p,k,i));
    if(emsq<=0) { skip_event=true; return res; }
    double den=2.0/emsq;
    double y=dot(p,i,j)*den;
    if(y<=0||y>=1) { skip_event=true; return res; }
    double zi=dot(p,i,k)*den;
    if(zi<=0||zi>=1) { skip_event=true; return res; }
    double zj=dot(p,j,k)*den;
    if(zj<=0||zj>=1) { skip_event=true; return res; }
    double oy=1.0/(1-y), zti=zi*oy;
    for(int m=0;m<4;m++) {
        res.q[m][ijf-1] = p[m][i-1]+p[m][j-1]-y*oy*p[m][k-1];
        res.q[m][kf-1] = oy*p[m][k-1];
        res.q[m][4]=p[m][4]; res.q[m][5]=p[m][5]; res.q[m][6]=p[m][6];
    }
    res.jac = jactwo(res.q);
    res.jac = res.jac/(4.0*NPOW1*NPOW1*(1-zi)*(1-zj)*pow(y,XPOW1))*(2-zi-zj);
    res.jac /= 2;
    if(perm < 0) { res.s=0; return res; }
    res.s = mattwo(res.q);
    res.s = CF*res.s*(2/(1-zti*(1-y))-(1+zti));
    res.s = res.s*16*PISQ/(y*emsq);
    return res;
}

static const int SUBFOR_IPERM[10][4] = {
    {1,3,2,4},{1,3,4,2},{1,4,2,3},{1,4,3,2},
    {2,4,1,3},{2,4,3,1},{2,3,1,4},{2,3,4,1},
    {3,4,1,2},{3,4,2,1}
};
static const int SUBFOR_IJF[10]={1,1,1,1,2,2,2,2,3,3};
static const int SUBFOR_KF[10]={2,3,2,3,1,3,1,3,1,2};
static const int SUBFOR_LF[10]={3,2,3,2,3,1,3,1,2,1};

struct SubForResult { P4x7 q; double s, jac; bool keep; };

static SubForResult subfor(int perm, const P4x7 p) {
    SubForResult res; memset(&res,0,sizeof(res));
    int ap = abs(perm);
    const int *idx = SUBFOR_IPERM[ap-1];
    int i=idx[0], j=idx[1], k=idx[2], l=idx[3];
    int ijf=SUBFOR_IJF[ap-1], kf=SUBFOR_KF[ap-1], lf=SUBFOR_LF[ap-1];
    double emsq = 2*(dot(p,i,j)+dot(p,j,k)+dot(p,k,i));
    if(emsq<=0) { skip_event=true; return res; }
    double den=2.0/emsq;
    double y=dot(p,i,j)*den;
    if(y<=0||y>=1) { skip_event=true; return res; }
    double zi=dot(p,i,k)*den;
    if(zi<=0||zi>=1) { skip_event=true; return res; }
    double zj=dot(p,j,k)*den;
    if(zj<=0||zj>=1) { skip_event=true; return res; }
    double oy=1.0/(1-y), zti=zi*oy, ztj=zj*oy;
    for(int m=0;m<4;m++) {
        res.q[m][ijf-1]=p[m][i-1]+p[m][j-1]-y*oy*p[m][k-1];
        res.q[m][kf-1]=oy*p[m][k-1];
        res.q[m][lf-1]=p[m][l-1];
        res.q[m][4]=p[m][4]; res.q[m][5]=p[m][5]; res.q[m][6]=p[m][6];
    }
    double qusq=dot(res.q,5,5);
    double ox1=2*dot(res.q,2,3)/qusq, ox2=2*dot(res.q,1,3)/qusq;
    if(ox1<CUTOFF||ox2<CUTOFF||1-ox1-ox2<CUTOFF) { skip_event=true; return res; }
    if(ox1<CUTUP||ox2<CUTUP||1-ox1-ox2<CUTUP) res.keep=true;
    // Jacobian
    double jac=0;
    for(int m_perm=1;m_perm<=NPERM3;m_perm++) {
        SubResult sr = subthr(-m_perm, res.q);
        if(skip_event) return res;
        jac += sr.jac;
    }
    if(ap<=8) jac=jac/(2.0*NPOW2*NPOW2*(1-zi)*pow(y,XPOW2));
    else jac=jac/(4.0*NPOW2*NPOW2*(1-zi)*(1-zj)*pow(y,XPOW2))*(2-zi-zj);
    jac=jac*qusq/emsq;
    jac/=12;
    if(ap>8) jac*=2;
    res.jac=jac;
    if(perm<0) { res.s=0; return res; }
    double s1=0;
    if(perm<=8) {
        s1 = matthr(res.q);
        s1 = s1*(2/(1-zti*(1-y))-(1+zti));
        if(kf==3) s1 *= HF*CA;
        else s1 *= (CF-HF*CA);
        // Permute Q
        if(perm<=4) { for(int m=0;m<4;m++) { double t=res.q[m][0]; res.q[m][0]=res.q[m][1]; res.q[m][1]=res.q[m][2]; res.q[m][2]=t; } }
        else { for(int m=0;m<4;m++) std::swap(res.q[m][1],res.q[m][2]); }
    }
    double den_val=1.0/(y*emsq);
    double s2 = matthr(res.q);
    double v[4];
    for(int m=0;m<4;m++) v[m]=zti*p[m][i-1]-ztj*p[m][j-1];
    double vv=-zti*ztj*y*emsq;
    double s3=conthr(res.q,v,vv);
    s3=4*zti*ztj*s3;
    if(perm<=8) {
        s2=s2-s3;
        if((perm-1)%4<=1) s2=s2*HF*TR*(NF-HF)*2;
        else s2=s2*HF*TR;
    } else {
        s2=s2*(2/(1-zti*(1-y))+2/(1-ztj*(1-y))-4)+s3;
        s2=s2*HF*CA;
    }
    s1/=2;
    if(perm<=8) s2/=4; else s2/=2;
    res.s = (s1+s2)*16*PISQ*den_val;
    if(perm<=8) {
        CASUB=s1/(s1+s2);
        TFSUB=(1-CASUB)/(TR*CF)*ONF;
        if(kf==3) { CFSUB=0; CASUB=CASUB/(CA*CF); }
        else { CFSUB=CASUB/((CF-CA/2)*CF); CASUB=CASUB/((CA-2*CF)*CF); }
    } else { CASUB=1.0/(CA*CF); CFSUB=0; TFSUB=0; }
    return res;
}

// ============================================================
// Observables
// ============================================================
static double calc_thrust(const P4x7 p, int n) {
    if(n==4) {
        double t=0;
        for(int kk=2;kk<=n;kk++) for(int jj=1;jj<kk;jj++) {
            double ta[3]={p[1][jj-1]*p[2][kk-1]-p[2][jj-1]*p[1][kk-1],
                          p[2][jj-1]*p[0][kk-1]-p[0][jj-1]*p[2][kk-1],
                          p[0][jj-1]*p[1][kk-1]-p[1][jj-1]*p[0][kk-1]};
            double pt[3]={0,0,0};
            for(int ii=1;ii<=n;ii++) if(ii!=jj&&ii!=kk) {
                double dp=p[0][ii-1]*ta[0]+p[1][ii-1]*ta[1]+p[2][ii-1]*ta[2];
                if(dp>=0) { pt[0]+=p[0][ii-1]; pt[1]+=p[1][ii-1]; pt[2]+=p[2][ii-1]; }
                else { pt[0]-=p[0][ii-1]; pt[1]-=p[1][ii-1]; pt[2]-=p[2][ii-1]; }
            }
            for(int combo=0;combo<4;combo++) {
                int sj=(combo<2)?1:-1, sk=(combo%2==0)?1:-1;
                double pc[3]={pt[0]+sj*p[0][jj-1]+sk*p[0][kk-1],
                              pt[1]+sj*p[1][jj-1]+sk*p[1][kk-1],
                              pt[2]+sj*p[2][jj-1]+sk*p[2][kk-1]};
                double tl=pc[0]*pc[0]+pc[1]*pc[1]+pc[2]*pc[2];
                if(tl>t) t=tl;
            }
        }
        return sqrt(t)*sqrt(1.0/dot(p,5,5));
    }
    double ors=sqrt(1.0/dot(p,5,5));
    double e1=dot(p,1,5)*ors, e2=dot(p,2,5)*ors, e3=dot(p,3,5)*ors;
    return std::max({e1,e2,e3})*ors*2;
}

static double calchjm(const P4x7 p, int n, double ors) {
    double s=p[3][4]*p[3][4];
    double taxis[3]={0,0,0};
    if(n<=3) {
        // For N<=3, thrust axis is along highest-energy parton
        // (same as main thrust calculation for N=3)
        double emax=0; int imax=0;
        for(int i=0;i<n;i++) if(p[3][i]>emax) { emax=p[3][i]; imax=i; }
        double tnorm=sqrt(SQ(p[0][imax])+SQ(p[1][imax])+SQ(p[2][imax]));
        taxis[0]=p[0][imax]/tnorm; taxis[1]=p[1][imax]/tnorm; taxis[2]=p[2][imax]/tnorm;
    } else {
        // For N>=4, find thrust axis using all 4 sign combinations
        // (same algorithm as main thrust calculation for N=4)
        double tmax=0;
        for(int kk=2;kk<=n;kk++) for(int jj=1;jj<kk;jj++) {
            double ta[3]={p[1][jj-1]*p[2][kk-1]-p[2][jj-1]*p[1][kk-1],
                          p[2][jj-1]*p[0][kk-1]-p[0][jj-1]*p[2][kk-1],
                          p[0][jj-1]*p[1][kk-1]-p[1][jj-1]*p[0][kk-1]};
            double pt[3]={0,0,0};
            for(int ii=1;ii<=n;ii++) if(ii!=jj&&ii!=kk) {
                double dp=p[0][ii-1]*ta[0]+p[1][ii-1]*ta[1]+p[2][ii-1]*ta[2];
                if(dp>=0) { pt[0]+=p[0][ii-1]; pt[1]+=p[1][ii-1]; pt[2]+=p[2][ii-1]; }
                else { pt[0]-=p[0][ii-1]; pt[1]-=p[1][ii-1]; pt[2]-=p[2][ii-1]; }
            }
            double pc[3][4];
            for(int m=0;m<3;m++) {
                pc[m][0]=pt[m]+p[m][jj-1]+p[m][kk-1];
                pc[m][1]=pt[m]+p[m][jj-1]-p[m][kk-1];
                pc[m][2]=pt[m]-p[m][jj-1]+p[m][kk-1];
                pc[m][3]=pt[m]-p[m][jj-1]-p[m][kk-1];
            }
            for(int i=0;i<4;i++) {
                double tl=pc[0][i]*pc[0][i]+pc[1][i]*pc[1][i]+pc[2][i]*pc[2][i];
                if(tl>tmax) { tmax=tl; taxis[0]=pc[0][i]; taxis[1]=pc[1][i]; taxis[2]=pc[2][i]; }
            }
        }
        double tnorm=sqrt(taxis[0]*taxis[0]+taxis[1]*taxis[1]+taxis[2]*taxis[2]);
        if(tnorm>0) { taxis[0]/=tnorm; taxis[1]/=tnorm; taxis[2]/=tnorm; }
    }
    // Divide into hemispheres using thrust axis
    double ph1[4]={0,0,0,0}, ph2[4]={0,0,0,0};
    for(int ii=1;ii<=n;ii++) {
        double dp=p[0][ii-1]*taxis[0]+p[1][ii-1]*taxis[1]+p[2][ii-1]*taxis[2];
        if(dp>=0) for(int m=0;m<4;m++) ph1[m]+=p[m][ii-1];
        else for(int m=0;m<4;m++) ph2[m]+=p[m][ii-1];
    }
    double m1sq=ph1[3]*ph1[3]-ph1[0]*ph1[0]-ph1[1]*ph1[1]-ph1[2]*ph1[2];
    double m2sq=ph2[3]*ph2[3]-ph2[0]*ph2[0]-ph2[1]*ph2[1]-ph2[2]*ph2[2];
    return std::max(m1sq,m2sq)/s;
}

static double calccp(const P4x7 p, int n) {
    double psum=0;
    for(int ii=1;ii<=n;ii++) psum+=sqrt(SQ(p[0][ii-1])+SQ(p[1][ii-1])+SQ(p[2][ii-1]));
    double theta[3][3]={{0,0,0},{0,0,0},{0,0,0}};
    for(int kk=1;kk<=n;kk++) {
        double pmag=sqrt(SQ(p[0][kk-1])+SQ(p[1][kk-1])+SQ(p[2][kk-1]));
        if(pmag>0) for(int ii=0;ii<3;ii++) for(int jj=0;jj<3;jj++)
            theta[ii][jj]+=p[ii][kk-1]*p[jj][kk-1]/pmag;
    }
    for(int ii=0;ii<3;ii++) for(int jj=0;jj<3;jj++) theta[ii][jj]/=psum;
    // C = 3*(1 - Tr(Theta^2))/2  where Tr(Theta)=1
    double trsq=0;
    for(int ii=0;ii<3;ii++) for(int jj=0;jj<3;jj++) trsq+=theta[ii][jj]*theta[jj][ii];
    double cp = 1.5*(1.0-trsq);
    return std::max(0.0, std::min(1.0, cp));
}

// ============================================================
// Histogram class
// ============================================================
struct Histogram {
    std::string name; int nbins; double xmin, xmax;
    double *bins; double overflow, underflow;
};
static std::map<int, Histogram> hists;

static void hbook(int id, const char* name, int nb, double xmin, double xmax) {
    Histogram h; h.name=name; h.nbins=nb; h.xmin=xmin; h.xmax=xmax;
    h.bins=new double[nb](); h.overflow=0; h.underflow=0;
    hists[id]=h;
}
static void hfill(int id, double x, double w) {
    auto &h=hists[id];
    if(x<h.xmin) h.underflow+=w;
    else if(x>=h.xmax) h.overflow+=w;
    else { int b=(int)((x-h.xmin)/(h.xmax-h.xmin)*h.nbins); b=std::min(b,h.nbins-1); h.bins[b]+=w; }
}
static void hscale(int id, double f) {
    auto &h=hists[id]; for(int i=0;i<h.nbins;i++) h.bins[i]*=f; h.overflow*=f; h.underflow*=f;
}
static void hwrite(int id, const char* fn) {
    auto &h=hists[id];
    double dx=(h.xmax-h.xmin)/h.nbins;
    std::ofstream f(fn);
    f << "# " << h.name << "\n";
    for(int i=0;i<h.nbins;i++) { double x=h.xmin+(i+0.5)*dx; char buf[64]; snprintf(buf,64,"%.6e %.6e\n",x,h.bins[i]/dx); f<<buf; }
}

// ============================================================
// Demo analysis
// ============================================================
static double csum[12], csqr[12], cs[12];

static void demo_init(int nb) {
    memset(csum,0,sizeof(csum)); memset(csqr,0,sizeof(csqr)); memset(cs,0,sizeof(cs));
    for(int i=1;i<=4;i++) { hbook(i,"(1-T)",nb,0.5,1.0); hbook(i+10,"(1-T)",nb,0.5,1.0); }
    for(int i=5;i<=8;i++) { hbook(i,"T",nb,0.5,1.0); hbook(i+10,"T",nb,0.5,1.0); }
    hbook(9,"(1-T) HI-RES",nb,0.9,1.0); hbook(19,"(1-T) HI-RES",nb,0.9,1.0);
    hbook(20,"RHO (HJM)",nb,0.0,0.5); hbook(30,"RHO (HJM)",nb,0.0,0.5);
    hbook(21,"C-PARAMETER",nb,0.0,1.0); hbook(31,"C-PARAMETER",nb,0.0,1.0);
    hbook(40,"HJM CF",nb,0.0,0.5); hbook(41,"HJM CA",nb,0.0,0.5); hbook(42,"HJM TR",nb,0.0,0.5);
    hbook(50,"HJM CF NLO",nb,0.0,0.5); hbook(51,"HJM CA NLO",nb,0.0,0.5); hbook(52,"HJM TR NLO",nb,0.0,0.5);
    hbook(43,"CP CF",nb,0.0,1.0); hbook(44,"CP CA",nb,0.0,1.0); hbook(45,"CP TR",nb,0.0,1.0);
    hbook(53,"CP CF NLO",nb,0.0,1.0); hbook(54,"CP CA NLO",nb,0.0,1.0); hbook(55,"CP TR NLO",nb,0.0,1.0);
}

static void demo(int n, int na, int itype, const P4x7 p, double weight) {
    if(n==0) {
        for(int i=0;i<12;i++) { csum[i]+=cs[i]; csqr[i]+=cs[i]*cs[i]; cs[i]=0; }
        return;
    }
    double ors = sqrt(1.0/dot(p,5,5));
    if(na==0) cs[0]+=weight;
    if(na==1) cs[1]+=weight;
    if(n<3) return;
    int ordr = 20-10*na;
    // Compute thrust and HJM (rho) together, tracking hemisphere assignment
    double t_val, rho;
    double s_val = dot(p,5,5);
    if(n==4) {
        double tmax=0;
        int bsign[4]={0,0,0,0};
        for(int kk=2;kk<=n;kk++) for(int jj=1;jj<kk;jj++) {
            double ta[3]={p[1][jj-1]*p[2][kk-1]-p[2][jj-1]*p[1][kk-1],
                          p[2][jj-1]*p[0][kk-1]-p[0][jj-1]*p[2][kk-1],
                          p[0][jj-1]*p[1][kk-1]-p[1][jj-1]*p[0][kk-1]};
            double pt[3]={0,0,0};
            int csign[4]={0,0,0,0};
            for(int ii=1;ii<=n;ii++) if(ii!=jj&&ii!=kk) {
                double dp=p[0][ii-1]*ta[0]+p[1][ii-1]*ta[1]+p[2][ii-1]*ta[2];
                if(dp>=0) { pt[0]+=p[0][ii-1]; pt[1]+=p[1][ii-1]; pt[2]+=p[2][ii-1]; csign[ii-1]=1; }
                else { pt[0]-=p[0][ii-1]; pt[1]-=p[1][ii-1]; pt[2]-=p[2][ii-1]; csign[ii-1]=-1; }
            }
            for(int combo=0;combo<4;combo++) {
                int sj=(combo<2)?1:-1, sk=(combo%2==0)?1:-1;
                double pc[3]={pt[0]+sj*p[0][jj-1]+sk*p[0][kk-1],
                              pt[1]+sj*p[1][jj-1]+sk*p[1][kk-1],
                              pt[2]+sj*p[2][jj-1]+sk*p[2][kk-1]};
                double tl=pc[0]*pc[0]+pc[1]*pc[1]+pc[2]*pc[2];
                if(tl>tmax) {
                    tmax=tl;
                    for(int i=0;i<n;i++) bsign[i]=csign[i];
                    bsign[jj-1]=sj; bsign[kk-1]=sk;
                }
            }
        }
        t_val=sqrt(tmax)*sqrt(1.0/s_val);
        // Compute hemisphere masses from tracked assignment using dot products
        double m1sq=0, m2sq=0;
        for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) {
            if(bsign[i]>=0 && bsign[j]>=0) m1sq+=2*dot(p,i+1,j+1);
            else if(bsign[i]<0 && bsign[j]<0) m2sq+=2*dot(p,i+1,j+1);
        }
        rho=std::max(m1sq,m2sq)/s_val;
    } else {
        double e1=dot(p,1,5)*ors, e2=dot(p,2,5)*ors, e3=dot(p,3,5)*ors;
        t_val=std::max({e1,e2,e3})*ors*2;
        rho=1-t_val; // For N=3, rho = 1-T exactly
    }
    hfill(1+ordr,t_val,(1-t_val)*weight*100);
    hfill(2+ordr,t_val,(1-t_val)*weight*CFSUB*100);
    hfill(3+ordr,t_val,(1-t_val)*weight*CASUB*100);
    hfill(4+ordr,t_val,(1-t_val)*weight*TFSUB*100);
    hfill(5+ordr,t_val,weight*100);
    hfill(6+ordr,t_val,weight*CFSUB*100);
    hfill(7+ordr,t_val,weight*CASUB*100);
    hfill(8+ordr,t_val,weight*TFSUB*100);
    hfill(9+ordr,t_val,(1-t_val)*weight*100);
    if(ordr==10) hfill(30,rho,rho*weight*100);
    if(ordr==10) { hfill(50,rho,rho*weight*CFSUB*100); hfill(51,rho,rho*weight*CASUB*100); hfill(52,rho,rho*weight*TFSUB*100); }
    if(ordr==0) hfill(20,rho,rho*weight*100);
    if(ordr==0) { hfill(40,rho,rho*weight*CFSUB*100); hfill(41,rho,rho*weight*CASUB*100); hfill(42,rho,rho*weight*TFSUB*100); }
    double cp=calccp(p,n);
    if(ordr==10) hfill(31,cp,cp*weight*100);
    if(ordr==10) { hfill(53,cp,cp*weight*CFSUB*100); hfill(54,cp,cp*weight*CASUB*100); hfill(55,cp,cp*weight*TFSUB*100); }
    if(ordr==0) hfill(21,cp,cp*weight*100);
    if(ordr==0) { hfill(43,cp,cp*weight*CFSUB*100); hfill(44,cp,cp*weight*CASUB*100); hfill(45,cp,cp*weight*TFSUB*100); }
    if(ordr==0) {
        cs[2]+=(1-t_val)*weight; cs[3]+=(1-t_val)*weight*CFSUB;
        cs[4]+=(1-t_val)*weight*CASUB; cs[5]+=(1-t_val)*weight*TFSUB;
        cs[6]+=weight; cs[7]+=weight*CFSUB; cs[8]+=weight*CASUB; cs[9]+=weight*TFSUB;
        cs[10]+=weight;
    }
}

static void demo_finalize(int nev) {
    double sf=csum[0];
    if(sf!=0) {
        for(int i=1;i<=9;i++) { hscale(i,1.0/sf); hscale(10+i,1.0/sf); }
        hscale(20,1.0/sf); hscale(30,1.0/sf); hscale(21,1.0/sf); hscale(31,1.0/sf);
        for(int id : {40,41,42,50,51,52,43,44,45,53,54,55}) hscale(id,1.0/sf);
        for(int i=0;i<11;i++) { csum[i+1]/=sf; csqr[i+1]/=(sf*sf); }
    }
    const char* names[]={"sigma_0","sigma_1","(1-T) ALL","(1-T) CF","(1-T) CA","(1-T) TR",
                         "T ALL","T CF","T CA","T TR","(1-T) HI-RES","T HI-RES"};
    printf("\nResults:\n");
    for(int i=0;i<12;i++) {
        double sqr_val=csqr[i]-csum[i]*csum[i]/nev;
        double err=(sqr_val>=0?1:-1)*sqrt(fabs(sqr_val));
        printf("  %-20s %15.5f    +-  %15.5f\n", names[i], csum[i], err);
    }
}

// ============================================================
// Main EVENT2 routine
// ============================================================
static void event2(int nev, double em, int nfl) {
    CA=3; CF=(CA*CA-1)/(2*CA); TR=HF;
    NF=nfl; ONF=(NF!=0)?1.0/NF:1.0;
    int nd=(NF+1)/2, nu=NF/2;
    double qd=-1.0/3, qu=qd+1;
    CQ=nd*qd*qd+nu*qu*qu;
    double aem=1.0/128;
    FPAL2=pow(4*PI*aem,2);
    CUTOFF=1e-12; CUTUP=1.0;
    METYPE=1;
    NRM=(METYPE==1)?389385.0:16*PI*em*em;
    NPOW1=2; NPOW2=2;
    XPOW1=1-1.0/NPOW1; XPOW2=1-1.0/NPOW2;
    COSP=1; COSM=1; COSZ=0;

    printf("\n This is EVENT2, a program for calculating jet quantities\n");
    printf(" in e+e- annihilation to next-to-leading order in alpha_s\n");
    printf(" If you use this program, please reference:\n");
    printf(" S.Catani & M.H.Seymour, Phys. Lett. B378 (1996) 287.\n");
    printf("\n Written by Mike Seymour, January 1996\n");
    printf(" Version 0.3, November 1997\n");
    printf(" C++ port 2025\n\n");
    printf(" NEV= %10d\n", nev);

    demo_init(100);
    P4x7 p;

    for(int iev=1; iev<=nev; iev++) {
        if(iev%10000==0) printf("  Event %d/%d\r", iev, nev);
        fflush(stdout);
        skip_event = false;
        CFSUB=1; CASUB=0; TFSUB=0; GGSUB=0; QQSUB=0; QPSUB=0;

        // 2-parton
        double wtwo = gentwo(em, p);
        if(skip_event) { demo(0,0,0,p,0); continue; }
        double jtwo = jactwo(p);
        double mtwo = mattwo(p);
        double weight = NRM*mtwo*wtwo/jtwo/nev;
        demo(2,0,0,p,weight);

        if(CUTUP>=1) {
            double vtwo_val = virtwo(p);
            weight = NRM*vtwo_val*wtwo/jtwo/nev;
            demo(2,1,2,p,weight);
        }

        // 3-parton
        bool keep3=false;
        skip_event=false;
        double wthr = genthr(p, keep3);
        if(skip_event) { skip_event=false; demo(0,0,0,p,0); continue; }

        double jthr=0;
        P4x7 q3[NPERM3]; double sthr[NPERM3];
        bool sub3_ok=true;
        for(int j=0;j<NPERM3;j++) {
            skip_event=false;
            SubResult sr = subthr(j+1, p);
            if(skip_event) { sub3_ok=false; break; }
            pcopy(q3[j], sr.q); sthr[j]=sr.s; jthr+=sr.jac;
        }
        if(!sub3_ok) { skip_event=false; demo(0,0,0,p,0); continue; }

        if(keep3) {
            double mthr_val = matthr(p);
            weight = NRM*mthr_val*wtwo*wthr/jthr/nev;
            demo(3,1,0,p,weight);
            for(int j=0;j<NPERM3;j++) {
                CFSUB=1; CASUB=0; TFSUB=0;
                weight = -NRM*sthr[j]*wtwo*wthr/jthr/nev;
                demo(2,1,1,q3[j],weight);
            }
            double vthr_val = virthr(p);
            weight = NRM*vthr_val*wtwo*wthr/jthr/nev;
            demo(3,2,2,p,weight);
        }

        // 4-parton
        bool keep4=false;
        skip_event=false;
        double wfor = genfor(p, keep4);
        if(skip_event) { skip_event=false; demo(0,0,0,p,0); continue; }

        double jfor=0;
        P4x7 q4[NPERM4]; double sfor_arr[NPERM4];
        double subs[6][NPERM4];
        bool sub4_ok=true;
        for(int j=0;j<NPERM4;j++) {
            skip_event=false;
            SubForResult sr = subfor(j+1, p);
            if(skip_event) { sub4_ok=false; break; }
            pcopy(q4[j], sr.q); sfor_arr[j]=sr.s; jfor+=sr.jac;
            subs[0][j]=CFSUB; subs[1][j]=CASUB; subs[2][j]=TFSUB;
            subs[3][j]=GGSUB; subs[4][j]=QQSUB; subs[5][j]=QPSUB;
            if(sr.keep) keep4=true;
        }
        if(!sub4_ok) { skip_event=false; demo(0,0,0,p,0); continue; }

        if(keep4) {
            double mfor_val = matfor(p);
            weight = NRM*mfor_val*wtwo*wthr*wfor/jfor/nev;
            demo(4,2,0,p,weight);
            for(int j=0;j<NPERM4;j++) {
                CFSUB=subs[0][j]; CASUB=subs[1][j]; TFSUB=subs[2][j];
                GGSUB=subs[3][j]; QQSUB=subs[4][j]; QPSUB=subs[5][j];
                weight = -NRM*sfor_arr[j]*wtwo*wthr*wfor/jfor/nev;
                demo(3,2,1,q4[j],weight);
            }
        }
        demo(0,0,0,p,0);
    }
    printf("  Event %d/%d\n", nev, nev);
    demo_finalize(nev);

    std::filesystem::create_directories("data");
    for(int id : {1,2,3,4,5,9,20,21,40,41,42,43,44,45}) { char fn[64]; snprintf(fn,64,"data/cpp_old_histogram_%d.dat",id); hwrite(id,fn); }
    for(int id : {11,12,13,14,15,19,30,31,50,51,52,53,54,55}) { char fn[64]; snprintf(fn,64,"data/cpp_old_histogram_%d.dat",id); hwrite(id,fn); }
}

int main(int argc, char* argv[]) {
    int nev = 1000000;
    if(argc>1) nev=atoi(argv[1]);
    std::random_device rd;
    rng_engine.seed(rd());
    event2(nev, 91.1876, 5);
    return 0;
}
