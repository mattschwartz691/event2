#!/usr/bin/env python3
"""
EVENT2 - NLO QCD e+e- annihilation event generator
Python port of thrust.f by M.H. Seymour

Catani-Seymour dipole subtraction method
Reference: S.Catani & M.H.Seymour, Phys. Lett. B378 (1996) 287.
"""

import numpy as np
import sys

# ============================================================
# Global constants (set in event2())
# ============================================================
PI = np.pi
PISQ = PI**2
HF = 0.5
CA = 3.0
CF = (CA**2 - 1) / (2 * CA)
TR = 0.5
CUTOFF = 1e-12
CUTUP = 1.0
METYPE = 1
NF = 5
ONF = 1.0 / NF if NF != 0 else 1.0
NPOW1 = 2
NPOW2 = 2
XPOW1 = 1 - 1.0 / NPOW1
XPOW2 = 1 - 1.0 / NPOW2
COSP = 1.0
COSM = 1.0
COSZ = 0.0

# Derived constants (set in event2)
CQ = 0.0
FPAL2 = 0.0
NRM = 0.0

# SUBCOM: color decomposition fractions from latest ME call
CFSUB = 0.0
CASUB = 0.0
TFSUB = 0.0
GGSUB = 0.0
QQSUB = 0.0
QPSUB = 0.0

NPERM3 = 2
NPERM4 = 10

# ============================================================
# Random number generator - use numpy for simplicity
# ============================================================
rng = np.random.default_rng()

def rangen(n):
    """Return n random numbers in (0,1)"""
    return rng.random(n)

# ============================================================
# Minkowski dot product
# ============================================================
def dot(p, i, j):
    """p is (4,7), indices i,j are 1-based Fortran style"""
    return (p[3, i-1]*p[3, j-1] - p[2, i-1]*p[2, j-1]
            - p[1, i-1]*p[1, j-1] - p[0, i-1]*p[0, j-1])

def vdot_vec(p, v, i):
    """Dot product of 4-vector v with p[:,i-1] (Minkowski)"""
    return p[3, i-1]*v[3] - p[2, i-1]*v[2] - p[1, i-1]*v[1] - p[0, i-1]*v[0]

# ============================================================
# Epsilon tensors
# ============================================================
def eps3(i, a, b):
    """3D epsilon contraction. i is 1-based index (1,2,3)."""
    s = [1, -1, 1]
    aa = []
    bb = []
    j = 1
    for _ in range(2):
        if i == j:
            j += 1
        aa.append(a[j-1])
        bb.append(b[j-1])
        j += 1
    return s[i-1] * (aa[0]*bb[1] - aa[1]*bb[0])

def eps4(i, a, b, c):
    """4D epsilon contraction. i is 1-based index (1..4)."""
    s = [1, -1, 1, 1]
    aa = []
    bb = []
    cc = []
    j = 1
    for _ in range(3):
        if i == j:
            j += 1
        aa.append(a[j-1])
        bb.append(b[j-1])
        cc.append(c[j-1])
        j += 1
    result = 0.0
    for j in range(3):
        result += cc[j] * eps3(j+1, aa, bb)
    return s[i-1] * result

# ============================================================
# Dilogarithm
# ============================================================
def dilog(x):
    """Spence function Li2(x)"""
    if x == 1.0:
        return PISQ / 6
    if x == 0.0:
        return 0.0
    if x > 1.0:
        # Not expected in normal use
        return PISQ / 3 - 0.5 * np.log(x)**2 - dilog(1.0 / x)
    if x < -1.0:
        return -PISQ / 6 - 0.5 * np.log(-x)**2 - dilog(1.0 / x)
    if x < 0:
        return -dilog(-x / (1 - x)) - 0.5 * np.log(1 - x)**2
    if x > 0.5:
        return PISQ / 6 - np.log(x) * np.log(1 - x) - dilog(1 - x)
    # Series for 0 <= x <= 0.5
    result = 0.0
    xn = 1.0
    for n in range(1, 50):
        xn *= x
        result += xn / (n * n)
    return result

# ============================================================
# Phase space generation
# ============================================================
class SkipEvent(Exception):
    """Raised when event should be skipped (RETURN 1 in Fortran)"""
    pass

def warner(subr, wtype):
    """Warning about numerical errors - skip event"""
    raise SkipEvent(f"Numerical error type {wtype} in {subr}")

def gentwo(em, p):
    """Generate 2-parton configuration"""
    r = rangen(5)
    e = em / 2
    tot = 4*COSP + 4*COSM + 3*COSZ
    if r[0] * tot < 4*COSP:
        c = 2 * max(r[1], r[2], r[3]) - 1
    elif r[0] * tot < 4*COSP + 4*COSM:
        c = 2 * min(r[1], r[2], r[3]) - 1
    else:
        c = 2*r[1] - 1
    s = 1 - c**2
    if s < 0:
        raise SkipEvent("GENTWO: s < 0")
    s = np.sqrt(s)
    a = 2 * PI * r[4]
    ca, sa = np.cos(a), np.sin(a)
    p[0, 0] =  e*ca*s;  p[1, 0] =  e*sa*s;  p[2, 0] =  e*c;  p[3, 0] = e
    p[0, 1] = -e*ca*s;  p[1, 1] = -e*sa*s;  p[2, 1] = -e*c;  p[3, 1] = e
    p[0, 4] = 0;  p[1, 4] = 0;  p[2, 4] = 0;    p[3, 4] = 2*e
    p[0, 5] = 0;  p[1, 5] = 0;  p[2, 5] = e;    p[3, 5] = e
    p[0, 6] = 0;  p[1, 6] = 0;  p[2, 6] = -e;   p[3, 6] = e
    w = 1.0 / (16 * PI * em**2)
    return w

def genthr(p):
    """Generate 3-parton configuration from 2-parton. Returns (w, keep)."""
    keep = False
    r = rangen(4)
    x1 = 1 - (r[0] * r[1])**NPOW1
    if x1 > 1:
        raise SkipEvent("GENTHR: x1 > 1")
    x2 = 2 - x1 - (1 - x1)**r[2]
    x = np.array([x1, x2])
    # Enforce cutoffs
    if 1 - x1 < CUTOFF or 1 - x2 < CUTOFF or x1 + x2 - 1 < CUTOFF:
        raise SkipEvent("GENTHR: cutoff")
    if 1 - x1 < CUTUP or 1 - x2 < CUTUP or x1 + x2 - 1 < CUTUP:
        keep = True
    # Choose emitter
    emit = int(r[3] * 2) + 1  # 1 or 2
    omit = 3 - emit
    gendip(p, emit, omit, 3, x)
    # Swap emitter and 3 half the time
    if int(4 * r[3]) % 2 == 1:
        for i in range(4):
            p[i, emit-1], p[i, 2] = p[i, 2], p[i, emit-1]
    emsq = dot(p, 5, 5)
    w = HF * emsq / (16 * PISQ)
    return w, keep

def genfor(p):
    """Generate 4-parton from 3-parton. Returns (w, keep)."""
    keep = False
    r = rangen(6)
    x1 = 1 - (r[0] * r[1])**NPOW2
    if x1 > 1:
        raise SkipEvent("GENFOR: x1 > 1")
    x2 = 2 - x1 - (1 - x1)**r[2]
    x = np.array([x1, x2])
    w = 0.0
    if 1 - x1 < CUTOFF or 1 - x2 < CUTOFF or x1 + x2 - 1 < CUTOFF:
        raise SkipEvent("GENFOR: cutoff")
    emit = int(r[3] * 3) + 1  # 1, 2, or 3
    omit = int(r[4] * 2) + 1  # 1 or 2
    if omit == emit:
        omit = 3
    gendip(p, emit, omit, 4, x)
    # Swap 3 and 4 half the time
    if r[5] > 0.5:
        for i in range(4):
            p[i, 2], p[i, 3] = p[i, 3], p[i, 2]
    # Check pair masses
    emsq = dot(p, 5, 5)
    for i in range(1, 4):
        for j in range(i+1, 5):
            if 2 * dot(p, i, j) < CUTOFF * emsq:
                raise SkipEvent("GENFOR: pair mass cutoff")
            if 2 * dot(p, i, j) < CUTUP * emsq:
                keep = True
    w = HF * emsq / (16 * PISQ)
    return w, keep

def gendip(p, emit, omit, thrd, x):
    """Generate 2->3 dipole emission."""
    r = rangen(1)
    ptdq = (x[0] + x[1] - 1) * (1 - x[0]) * (1 - x[1]) / x[0]**2
    if ptdq < 0:
        raise SkipEvent("GENDIP: ptdq < 0")
    ptdq = np.sqrt(ptdq)
    c_vec, d_vec = gtperp(ptdq, p, emit, omit, 6)
    angle = r[0] * 2 * PI
    q = np.zeros((4, 2))
    for i in range(4):
        q[i, 0] = x[0] * p[i, omit-1]
        q[i, 1] = ((1 - (1 - x[1]) / x[0]) * p[i, emit-1]
                    + (1 - x[0]) * (1 - x[1]) / x[0] * p[i, omit-1]
                    + np.cos(angle) * c_vec[i] + np.sin(angle) * d_vec[i])
    for i in range(4):
        p[i, thrd-1] = p[i, emit-1] + p[i, omit-1] - q[i, 0] - q[i, 1]
        p[i, omit-1] = q[i, 0]
        p[i, emit-1] = q[i, 1]

def gtperp(ptdq, p, i, j, k):
    """Find vectors perpendicular to p[i] and p[j]."""
    dij = dot(p, i, j)
    dik = dot(p, i, k)
    djk = dot(p, j, k)
    if dik <= 0 or djk <= 0:
        raise SkipEvent("GTPERP: dik or djk <= 0")
    ptf = ptdq / np.sqrt(dik * djk)
    c_vec = np.zeros(4)
    for l in range(4):
        c_vec[l] = ptf * (dij * p[l, k-1] - djk * p[l, i-1] - dik * p[l, j-1])
    d_vec = np.zeros(4)
    for l in range(4):
        # eps4 with 1-based index l+1
        d_vec[l] = eps4(l+1, p[:, i-1], p[:, j-1], c_vec) / dij
    return c_vec, d_vec

# ============================================================
# Jacobian factors
# ============================================================
def jactwo(p):
    """Two-parton Jacobian factor"""
    cp = dot(p, 1, 7) * dot(p, 5, 5) / (dot(p, 1, 5) * dot(p, 7, 5))
    cm = dot(p, 1, 6) * dot(p, 5, 5) / (dot(p, 1, 5) * dot(p, 6, 5))
    return (COSZ + COSP*cp**2 + COSM*cm**2) * 3 / (3*COSZ + 4*COSP + 4*COSM)

# ============================================================
# Matrix elements
# ============================================================
def mattwo(p):
    """Two-parton tree-level matrix element"""
    if METYPE == 0:
        return 1.0
    elif METYPE == 1:
        emsq = dot(p, 5, 5)
        m = 2 * (-8 * dot(p, 1, 6) * dot(p, 2, 6)) + emsq/2 * (4 * emsq)
        m = m / 4 / emsq
        m = m * FPAL2 * CA * CQ * 4 / emsq
        return m
    else:
        raise ValueError("Unknown METYPE in mattwo")

def matthr(p):
    """Three-parton tree-level matrix element"""
    if METYPE == 0:
        emsq = dot(p, 5, 5)
        s13 = 2 * dot(p, 1, 3)
        s23 = 2 * dot(p, 2, 3)
        e1 = emsq - s23
        e2 = emsq - s13
        return CF * 16 * PISQ * (e1**2 + e2**2) / (emsq * s13 * s23)
    elif METYPE == 1:
        emsq = dot(p, 5, 5)
        s13 = 2 * dot(p, 1, 3)
        s23 = 2 * dot(p, 2, 3)
        e1 = emsq - s23
        e2 = emsq - s13
        k1 = 2 * dot(p, 1, 6)
        k2 = 2 * dot(p, 2, 6)
        k3 = 2 * dot(p, 3, 6)
        m = CF * 16 * PISQ / (s13 * s23) * (
            2 * (2*(k1**2*s23 + k2**2*s13
                     - k1*k2*(e1+e2) - k2*k3*e2 - k3*k1*e1))
            + emsq/2 * (4*(e1**2 + e2**2)))
        m = m / 4 / emsq
        m = m * FPAL2 * CA * CQ * 4 / emsq
        return m
    else:
        raise ValueError("Unknown METYPE in matthr")

def conthr(p, v, vv):
    """Contracted 3-parton matrix element with vector v.
    v is perpendicular to gluon (p3), v.v = vv != 0.
    Average over v's azimuth around p3 = half of matthr."""
    global CFSUB, CASUB, TFSUB, GGSUB, QQSUB, QPSUB
    if METYPE == 0:
        emsq = dot(p, 5, 5)
        omsq = 1.0 / emsq
        y1 = 2 * dot(p, 2, 3)
        y2 = 2 * dot(p, 1, 3)
        t = CF * 16 * PISQ / (y1 * y2)**2
        vd1 = vdot_vec(p, v, 1)
        vd2 = vdot_vec(p, v, 2)
        m = -t * (2 * (vd1*y1 - vd2*y2)**2 / vv
                   - HF * (y1**2 + y2**2) * y1 * y2 * omsq)
        return m
    elif METYPE == 1:
        emsq = dot(p, 5, 5)
        omsq = 1.0 / emsq
        y1 = 2 * dot(p, 2, 3)
        y2 = 2 * dot(p, 1, 3)
        l1 = 2 * dot(p, 1, 7)
        l2 = 2 * dot(p, 2, 7)
        dots_fac = 1.0 / (vv * (y1 + y2)**2)
        # Coupling strengths
        cvv = CQ * FPAL2
        caa = 0.0
        # Vector-vector part
        vd1 = vdot_vec(p, v, 1)
        vd2 = vdot_vec(p, v, 2)
        vd6 = vdot_vec(p, v, 6)
        vd7 = vdot_vec(p, v, 7)
        t = CF * 16 * PISQ * CA * cvv / (y1 * y2)**2
        t1 = t * 4 * (y1**2*(l2**2 + (emsq-l2)**2) + y2**2*(l1**2 + (emsq-l1)**2)
                       + 2*y1*y2*(l1*emsq + l2*emsq - 2*l1*l2)) * omsq**2 * dots_fac
        t2 = t * 4 * (y2*(emsq - 2*l1) - y1*(emsq - 2*l2)) * y1*y2 * omsq**2 * dots_fac
        t3 = t * 8 * (y1*y2*omsq)**2 * dots_fac
        t4 = t * ((emsq - y1 - l1 - l2)**2 + (emsq - y2 - l1 - l2)**2) * y1*y2*omsq
        # Axial-axial part (caa=0 for METYPE=1, so these contribute 0)
        # t = CF * 16 * PISQ * CA * caa / (y1 * y2)**2
        # ... (all zero)
        m = (-t1 * (vd1*y1 - vd2*y2)**2
             - t2 * 2 * (vd1*y1 - vd2*y2) *
               (vd7*(y2 + y1 - emsq + l1 + l2) - (emsq - l1 - l2)*vd6)
             - t3 * (vd7*(y2 + y1 - emsq + l1 + l2) - (emsq - l1 - l2)*vd6)**2
             + t4)
        return m
    else:
        raise ValueError("Unknown METYPE in conthr")

# ============================================================
# ERT functions (4-parton matrix elements)
# ============================================================
def erta(p, i, j, k, l):
    s12 = 2*dot(p,i,j); s13 = 2*dot(p,i,k); s14 = 2*dot(p,i,l)
    s23 = 2*dot(p,j,k); s24 = 2*dot(p,j,l); s34 = 2*dot(p,k,l)
    s134 = s13+s14+s34; s234 = s23+s24+s34; s = s12+s13+s14+s23+s24+s34
    return ((s12*s34**2 - s13*s24*s34 + s14*s23*s34 + 3*s12*s23*s34
             + 3*s12*s14*s34 + 4*s12**2*s34 - s13*s23*s24 + 2*s12*s23*s24
             - s13*s14*s24 - 2*s12*s13*s24 + 2*s12**2*s24 + s14*s23**2
             + 2*s12*s23**2 + s14**2*s23 + 4*s12*s14*s23 + 4*s12**2*s23
             + 2*s12*s14**2 + 2*s12*s13*s14 + 4*s12**2*s14 + 2*s12**2*s13
             + 2*s12**3) / (2*s13*s134*s234*s24)
            + (s24*s34 + s12*s34 + s13*s24 - s14*s23 + s12*s13) / (s13*s134**2)
            + 2*s23*(s - s13) / (s13*s134*s24)
            + s34 / (2*s13*s24))

def ertb(p, i, j, k, l):
    s12 = 2*dot(p,i,j); s13 = 2*dot(p,i,k); s14 = 2*dot(p,i,l)
    s23 = 2*dot(p,j,k); s24 = 2*dot(p,j,l); s34 = 2*dot(p,k,l)
    s123 = s12+s13+s23; s124 = s12+s14+s24; s134 = s13+s14+s34; s234 = s23+s24+s34
    s = s12+s13+s14+s23+s24+s34
    return ((s12*s24*s34 + s12*s14*s34 - s13*s24**2 + s13*s14*s24
             + 2*s12*s14*s24) / (s13*s134*s23*s14)
            + s12*(s+s34)*s124 / (s134*s234*s14*s24)
            - (2*s13*s24 + s14**2 + s13*s23 + 2*s12*s13) / (s13*s134*s14)
            + s12*s123*s124 / (2*s13*s14*s23*s24))

def ertc(p, i, j, k, l):
    s12 = 2*dot(p,i,j); s13 = 2*dot(p,i,k); s14 = 2*dot(p,i,l)
    s23 = 2*dot(p,j,k); s24 = 2*dot(p,j,l); s34 = 2*dot(p,k,l)
    s134 = s13+s14+s34; s234 = s23+s24+s34
    result = (-(5*s12*s34**2 + 2*s12*s24*s34 + 2*s12*s23*s34 + 2*s12*s14*s34
                + 2*s12*s13*s34 + 4*s12**2*s34 - s13*s24**2 + s14*s23*s24
                + s13*s23*s24 + s13*s14*s24 - s12*s14*s24 - s13**2*s24
                - 3*s12*s13*s24 - s14*s23**2 - s14**2*s23 + s13*s14*s23
                - 3*s12*s14*s23 - s12*s13*s23) / (4*s134*s234*s34**2)
             + (3*s12*s34**2 - 3*s13*s24*s34 + 3*s12*s24*s34 + 3*s14*s23*s34
                - s13*s24**2 - s12*s23*s34 + 6*s12*s14*s34 + 2*s12*s13*s34
                - 2*s12**2*s34 + s14*s23*s24 - 3*s13*s23*s24 - 2*s13*s14*s24
                + 4*s12*s14*s24 + 2*s12*s13*s24 + 3*s14*s23**2 + 2*s14**2*s23
                + 2*s14**2*s12 + 2*s12**2*s14 + 6*s12*s14*s23 - 2*s12*s13**2
                - 2*s12**2*s13) / (4*s13*s134*s234*s34)
             + (2*s12*s34**2 - 2*s13*s24*s34 + s12*s24*s34 + 4*s13*s23*s34
                + 4*s12*s14*s34 + 2*s12*s13*s34 + 2*s12**2*s34 - s13*s24**2
                + 3*s14*s23*s24 + 4*s13*s23*s24 - 2*s13*s14*s24 + 4*s12*s14*s24
                + 2*s12*s13*s24 + 2*s14*s23**2 + 4*s13*s23**2 + 2*s13*s14*s23
                + 2*s12*s14*s23 + 4*s12*s13*s23 + 2*s12*s14**2 + 4*s12**2*s13
                + 4*s12*s13*s14 + 2*s12**2*s14) / (4*s13*s134*s24*s34))
    result -= (s12*s34**2 - 2*s14*s24*s34 - 2*s13*s24*s34 - s14*s23*s34
                + s13*s23*s34 + s12*s14*s34 + 2*s12*s13*s34 - 2*s14**2*s24
                - 4*s13*s14*s24 - 4*s13**2*s24 - s14**2*s23 - s13**2*s23
                + s12*s13*s14 - s12*s13**2) / (2*s13*s34*s134**2)
    result += (s12*s34**2 - 4*s14*s24*s34 - 2*s13*s24*s34 - 2*s14*s23*s34
                  - 4*s13*s23*s34 - 4*s12*s14*s34 - 4*s12*s13*s34 - 2*s13*s14*s24
                  + 2*s13**2*s24 + 2*s14**2*s23 - 2*s13*s14*s23 - s12*s14**2
                  - 6*s12*s13*s14 - s12*s13**2) / (4*s34**2*s134**2)
    return result

def ertd(p, i, j, k, l):
    s12 = 2*dot(p,i,j); s13 = 2*dot(p,i,k); s14 = 2*dot(p,i,l)
    s23 = 2*dot(p,j,k); s24 = 2*dot(p,j,l); s34 = 2*dot(p,k,l)
    s123 = s12+s13+s23; s134 = s13+s14+s34
    return ((s13*s23*s34 + s12*s23*s34 - s12**2*s34 + s13*s23*s24
             + 2*s12*s23*s24 - s14*s23**2 + s12*s13*s24 + s12*s14*s23
             + s12*s13*s14) / (s13**2*s123**2)
            - (s12*s34**2 - s13*s24*s34 + s12*s24*s34 - s14*s23*s34
               - s12*s23*s34 - s13*s24**2 + s14*s23*s24 - s13*s23*s24
               - s13**2*s24 + s14*s23**2) / (s13**2*s123*s134))

def erte(p, i, j, k, l):
    s12 = 2*dot(p,i,j); s13 = 2*dot(p,i,k); s14 = 2*dot(p,i,l)
    s23 = 2*dot(p,j,k); s24 = 2*dot(p,j,l); s34 = 2*dot(p,k,l)
    s123 = s12+s13+s23; s124 = s12+s14+s24; s134 = s13+s14+s34; s234 = s23+s24+s34
    return ((s12*s23*s34 - s12*s24*s34 + s12*s14*s34 + s12*s13*s34 + s13*s24**2
             - s14*s23*s24 + s13*s23*s24 + s13*s14*s24 + s13**2*s24 - s14*s23**2
             - s14**2*s23 - s13*s14*s23) / (s13*s23*s123*s134)
            - s12*(s12*s34 - s23*s24 - s13*s24 - s14*s23
                   - s14*s13) / (s13*s23*s123**2)
            - (s14+s13)*(s24+s23)*s34 / (s13*s23*s134*s234))

# ============================================================
# LEI functions (Leiden contracted matrix elements)
# ============================================================
def _pkdot(p, q, idx):
    """Minkowski dot of p[:,idx-1] with 4-vector q"""
    return p[3,idx-1]*q[3] - p[2,idx-1]*q[2] - p[1,idx-1]*q[1] - p[0,idx-1]*q[0]

def leia(p, q, i, j, k, l):
    """LEIA function: contracted ME with -Q(mu)Q(nu) for A-type."""
    p12=2*dot(p,i,j); p13=2*dot(p,i,k); p14=2*dot(p,i,l)
    p23=2*dot(p,j,k); p24=2*dot(p,j,l); p34=2*dot(p,k,l)
    p15=p23+p24+p34; p25=p13+p14+p34; p35=p12+p14+p24
    q2=p12+p13+p14+p23+p24+p34
    p1k=_pkdot(p,q,i); p2k=_pkdot(p,q,j); p3k=_pkdot(p,q,k); p4k=_pkdot(p,q,l)
    result = 0
    result += p1k*p2k * (-2*q2*p12*p25 - q2*p14*p25 - q2*p23*p25 + p12*p13*p25
              + p12*p24*p25 + 2*p12*p25*p34 - p13*p23*p25 - 2*p13*p24*p25
              - p13*p25*p34 + 2*p14*p15*p24 - 2*p14*p23*p25 - p14*p24*p25
              - 2*p15*p23*p25 - 2*p15*p24*p25 - 2*p15*p25*p34 - p24*p25*p34)
    result += p1k*p3k * (-q2*p12 + q2*p24 + p12*p13 + p14*p24 + 2*p15*p24 - p24*p34) * p25
    result += p1k*p4k * (-q2*p12 - q2*p23 + p12*p13 + p12*p34 - p14*p23) * p25
    result += p1k**2 * (q2*p23 + q2*p24 - p13*p23 - p13*p24 - p24*p34) * p25
    result += p2k*p3k * (-q2*p12*p25 - q2*p14*p25 - 2*p12*p15*p25 + p12*p24*p25
              + p12*p25*p34 + 2*p14*p15*p24 - p14*p23*p25 - 4*p15*p23*p25
              - 2*p15*p24*p25 - 2*p15*p25*p34)
    result += p2k*p4k * (-q2*p12*p25 + q2*p13*p25 + p12*p24*p25 + 2*p13*p15*p25
              + p13*p23*p25 - p13*p25*p34 + 2*p14*p15*p24 - 2*p15*p23*p25
              - 2*p15*p24*p25)
    result += p2k**2 * (q2*p13 + q2*p14 + 2*p13*p15 - p13*p24 - p13*p34 - p14*p24 + 2*p15*p34) * p25
    result += p3k*p4k * (-2*p12*p15 + p12*p34 - p13*p24 - p14*p23 - 2*p15*p23 - p15*p25) * p25
    result += p3k**2 * (p14 + 2*p15) * p24 * p25
    result += p4k**2 * p13 * p23 * p25
    # KK terms commented out in Fortran
    return result / (p15 * p25**2 * p13 * p24)

def leib(p, q, i, j, k, l):
    """LEIB function: contracted ME with -Q(mu)Q(nu) for B-type."""
    p12=2*dot(p,i,j); p13=2*dot(p,i,k); p14=2*dot(p,i,l)
    p23=2*dot(p,j,k); p24=2*dot(p,j,l); p34=2*dot(p,k,l)
    p15=p23+p24+p34; p25=p13+p14+p34; p35=p12+p14+p24; p45=p12+p13+p23
    q2=p12+p13+p14+p23+p24+p34
    p1k=_pkdot(p,q,i); p2k=_pkdot(p,q,j); p3k=_pkdot(p,q,k); p4k=_pkdot(p,q,l)
    result = 0
    result += p1k*p2k * (-4*q2*p14*p24*p45 - 2*p12*p15*p25*p34 - p12*p15*p25*p35
              - p12*p15*p25*p45 + 8*p13*p15*p23*p24 + 4*p13*p15*p24*p34
              + 4*p13*p15*p24**2 + 4*p14*p15*p23*p24 + 2*p14*p15*p24*p45
              + 2*p14*p24*p25*p45 - 4*p15*p23*p24*p25 + 4*p15*p23*p24*p34)
    result += p1k*p3k * (-p12*p14*p15*p25 - 2*p12*p14*p24*p45 + p12*p15*p24*p25
              + 4*p12*p15*p24*p34 - p12**2*p15*p25 - 4*p13*p15*p24**2
              + 4*p14*p15*p23*p24)
    result += p1k*p4k * (-p12*p13*p15*p25 - 2*p12*p14*p24*p45 + p12*p15*p23*p25
              - p12**2*p15*p25 + 4*p13*p15*p23*p24 + 4*p14*p15*p23*p24)
    result += p1k**2 * (2*q2*p14*p24*p45 - 2*p12*p14*p24*p45 + p12*p15**2*p25
              - 2*p14*p24*p25*p45 - 4*p15*p23*p24*p34)
    result += p2k*p3k * (4*p12*p13*p15*p24 + p12*p14*p15*p25 - 2*p12*p14*p24*p45
              - p12*p15*p24*p25 - p12**2*p15*p25 + 4*p13*p15*p23*p24
              + 4*p13*p15*p24**2)
    result += p2k*p4k * (-4*p12*p13*p15*p24 + p12*p13*p15*p25 - 8*p12*p14*p15*p24
              - 2*p12*p14*p24*p45 - p12*p15*p23*p25 - 4*p12*p15*p24*p34
              - p12**2*p15*p25 - 4*p13*p14*p15*p24 + 4*p13*p15*p23*p24
              + 4*p13*p15*p24**2 - 4*p13**2*p15*p24)
    result += p2k**2 * (2*q2*p14*p24*p45 - 2*p12*p14*p24*p45 + p12*p15*p25**2
              - 4*p13*p14*p15*p24 - 4*p13*p15*p24*p34 - 4*p13**2*p15*p24
              - 2*p14*p15*p24*p45)
    result += p3k*p4k * (-2*p12*p25 - 4*p14*p24) * p12*p15
    result += p3k**2 * (-4*p12*p14*p15*p24)
    # KK terms commented out
    return result / (2*p13*p14*p15*p23*p24*p25)

def leic(p, q, i, j, k, l):
    """LEIC function."""
    p12=2*dot(p,i,j); p13=2*dot(p,i,k); p14=2*dot(p,i,l)
    p23=2*dot(p,j,k); p24=2*dot(p,j,l); p34=2*dot(p,k,l)
    p15=p23+p24+p34; p25=p13+p14+p34; p35=p12+p14+p24; p45=p12+p13+p23
    q2=p12+p13+p14+p23+p24+p34
    p1k=_pkdot(p,q,i); p2k=_pkdot(p,q,j); p3k=_pkdot(p,q,k); p4k=_pkdot(p,q,l)
    result = 0
    result += p1k*p2k * (-4*p12*p13*p15*p25*p34 + 6*p12*p13*p24*p25*p34
              - 2*p12*p14*p15*p25*p34 - 2*p12*p14*p24*p25*p34
              - 2*p12*p15*p25*p34**2 + 2*p12*p24*p25*p34**2
              + 4*p13*p14*p15*p24*p34 - 2*p13*p14*p15*p25*p34
              - 3*p13*p14*p23*p24*p25 - p13*p14*p24**2*p25 + p13*p14**2*p15*p24
              - 2*p13*p15*p23*p25*p34 + p13*p15*p24*p25*p34 - p13*p15*p24*p34**2
              - p13*p15*p25*p34**2 + p13*p23*p24*p25*p34 - 2*p13*p24**2*p25*p34
              + 6*p13**2*p14*p15*p24 - p13**2*p23*p24*p25 + p13**2*p24*p25*p34
              - 3*p13**2*p24**2*p25 + p13**3*p15*p24 - p14*p15*p23*p25*p34
              - 2*p14*p15*p24*p25*p34 - 2*p14*p15*p25*p34**2
              - 3*p14*p23*p24*p25*p34 + p14*p24*p25*p34**2 - 2*p14*p24**2*p25*p34
              - p14**2*p15*p25*p34 - p14**2*p24*p25*p34 + p15*p23*p25*p34**2
              + p15*p24*p25*p34**2 + p15*p25*p34**3 + p24*p25*p34**3
              - p24**2*p25*p34**2)
    result += p1k*p3k * (3*p12*p13*p34 - p12*p14*p34 - p12*p34**2 + p13*p14*p24
              + 2*p13*p15*p34 - p13**2*p24 - p14*p15*p34 + 3*p14*p24*p34
              + p15*p34**2 - 3*p24*p34**2) * p24*p25
    result += p1k*p4k * (-2*p12*p13*p15*p34 + 3*p12*p13*p24*p34 - p12*p14*p15*p34
              - p12*p14*p24*p34 - 3*p12*p15*p34**2 + 3*p12*p24*p34**2
              - p13*p14*p23*p24 - p13*p15*p23*p34 - 2*p13*p15*p24*p34
              - 2*p13*p23*p24*p34 + p13**2*p23*p24 + 2*p14*p15*p23*p34
              - 3*p14*p23*p24*p34 + p23*p24*p34**2) * p25
    result += p1k**2 * (2*p13*p15 - 3*p13*p23 - 3*p13*p24 + p14*p15 + p14*p23
              + p14*p24 + 3*p15*p34 + p23*p34 - 3*p24*p34) * p24*p25*p34
    result += p2k*p3k * (-2*p12*p13*p15*p25*p34 + p12*p13*p24*p25*p34
              - p12*p14*p15*p25*p34 - 3*p12*p14*p24*p25*p34 - p12*p15*p25*p34**2
              + p12*p24*p25*p34**2 + 2*p13*p14*p15*p24*p34 - p13*p14*p15*p25*p34
              - p13*p14*p23*p24*p25 - 2*p13*p14*p24*p25*p34 + p13*p14*p24**2*p25
              - 2*p13*p14**2*p15*p24 - 4*p13*p15*p23*p25*p34 - 2*p13*p15*p25*p34**2
              + 2*p13**2*p14*p15*p24 - 2*p14*p15*p23*p25*p34 - 3*p14*p15*p24*p25*p34
              - 2*p14*p15*p25*p34**2 - 3*p14*p23*p24*p25*p34 - p14*p24**2*p25*p34
              - p14**2*p24*p25*p34)
    result += p2k*p4k * (-p12*p13*p15*p25*p34 + 2*p12*p13*p24*p25*p34
              - 2*p12*p14*p15*p25*p34 - 2*p12*p14*p24*p25*p34
              - 2*p12*p24*p25*p34**2 + 4*p13*p14*p15*p24*p34
              - p13*p14*p15*p25*p34 + p13*p14*p24*p25*p34
              - 2*p13*p15*p23*p25*p34 - 3*p13*p15*p24*p25*p34
              - p13*p15*p25*p34**2 + 3*p13*p23*p24*p25*p34
              - 2*p13*p24*p25*p34**2 + p13*p24**2*p25*p34
              + 2*p13**2*p14*p15*p24 - 2*p13**2*p15*p24*p34
              + 2*p13**2*p15*p25*p34 + p13**2*p23*p24*p25
              - p13**2*p24**2*p25 - 2*p13**3*p15*p24
              - 2*p14*p15*p23*p25*p34 - 4*p14*p15*p24*p25*p34)
    result += p2k**2 * (2*p13*p14*p15 + p13*p14*p24 + p13*p15*p34 - p13*p24*p34
              + 2*p13**2*p15 - p13**2*p24 + 2*p14*p15*p34 + 2*p14*p24*p34
              + 2*p14**2*p15 + 2*p14**2*p24) * p25*p34
    result += p3k*p4k * (-p12*p13*p15*p34 + 2*p12*p13*p24*p34 - p12*p14*p15*p34
              - p12*p15*p34**2 + 2*p12*p24*p34**2 - 2*p13*p14*p23*p24
              - 2*p13*p15*p23*p34 - 2*p13*p24**2*p34 - 2*p13**2*p24**2
              - 2*p14*p23*p24*p34) * p25
    result += p3k**2 * (2*p13*p14*p24 + 2*p13*p15*p34 + 2*p14*p24*p34) * p24*p25
    result += p4k**2 * (2*p12*p15*p34 + 2*p13*p23*p24 + 2*p23*p24*p34) * p13*p25
    # KK terms commented out
    return result / (2*p15*p25**2*p13*p34**2*p24)

def leid(p, q, ii, jj, kkk, ll):
    """LEID function with ERT->Leiden notation conversion."""
    # Convert from ERT notation (Q'QQ'BARQBAR) to Leiden (QQBARQ'BARQ')
    i = jj; j = ll; k = kkk; l = ii
    p12=2*dot(p,i,j); p13=2*dot(p,i,k); p14=2*dot(p,i,l)
    p23=2*dot(p,j,k); p24=2*dot(p,j,l); p34=2*dot(p,k,l)
    p15=p23+p24+p34; p25=p13+p14+p34; p35=p12+p14+p24; p45=p12+p13+p23
    q2=p12+p13+p14+p23+p24+p34
    p1k=_pkdot(p,q,i); p2k=_pkdot(p,q,j); p3k=_pkdot(p,q,k); p4k=_pkdot(p,q,l)
    result = 0
    result += p1k*p2k * (-2*p12*p25*p34 - 4*p13*p14*p15 - 2*p13*p15*p34
              + 2*p13*p24*p25 - 2*p14*p15*p34 + 2*p14*p23*p25) / p25
    result += p1k*p3k * (-p12*p34 - 2*p14*p24 + p24*p25)
    result += p1k*p4k * (-p12*p34 - 2*p13*p23 + p23*p25)
    result += p1k**2 * (p23 + p24) * p34
    result += p2k*p3k * (-p12*p25*p34 - 4*p13*p14*p15 - 2*p13*p15*p34
              + 3*p14*p15*p25 - 2*p14*p15*p34 - 2*p14*p24*p25) / p25
    result += p2k*p4k * (-p12*p25*p34 - 4*p13*p14*p15 + 3*p13*p15*p25
              - 2*p13*p15*p34 - 2*p13*p23*p25 - 2*p14*p15*p34) / p25
    result += p2k**2 * (p13 + p14) * p34
    result += p3k*p4k * (-2*p12*p34 + 2*p13*p24 + 2*p14*p23)
    result += p3k**2 * (-2*p14*p24)
    result += p4k**2 * (-2*p13*p23)
    # KK terms commented out
    return result / (p15*p25*p34**2)

def leie(p, q, ii, jj, kkk, ll):
    """LEIE function with ERT->Leiden notation conversion."""
    # Convert from ERT notation to Leiden
    i = jj; j = ll; k = kkk; l = ii
    p12=2*dot(p,i,j); p13=2*dot(p,i,k); p14=2*dot(p,i,l)
    p23=2*dot(p,j,k); p24=2*dot(p,j,l); p34=2*dot(p,k,l)
    p15=p23+p24+p34; p25=p13+p14+p34; p35=p12+p14+p24; p45=p12+p13+p23
    q2=p12+p13+p14+p23+p24+p34
    p1k=_pkdot(p,q,i); p2k=_pkdot(p,q,j); p3k=_pkdot(p,q,k); p4k=_pkdot(p,q,l)
    result = 0
    result += p1k*p2k * (-2*q2*p13*p15*p25 + q2*p23*p25**2 + 2*p13*p14*p15*p25
              - 4*p14*p15*p25*p45 - p14*p23*p25**2 + 2*p14**2*p15*p45
              - 2*p15*p23*p25*p34 + 2*p15*p25**2*p45
              - p23*p25**2*p45) / (p13*p25*p45)
    result += p1k*p3k * (-2*q2*p13*p15 + q2*p23*p25 - 2*p12*p14*p15
              - p14*p23*p25 - 2*p15*p23*p34 + 2*p15*p25*p45
              - p23*p25*p45) / (p13*p45)
    result += p1k*p4k * (2*q2*p25 + 2*p13*p15 - 2*p14*p25 - 2*p15*p25
              - 2*p15*p34 - 2*p25*p45) * p23 / (p13*p45)
    result += p1k**2 * (-2*p15*p23*p34) / (p13*p45)
    result += p2k*p3k * (-2*p12*p15*p25 + 2*p13*p15*p25 + 2*p14*p15*p45
              - 2*p23*p25**2) * p14 / (p13*p25*p45)
    result += p2k*p4k * (q2*p23*p25**2 + 2*p12*p15*p25*p34 - 2*p13*p15*p24*p25
              + 2*p14*p15*p23*p25 - 2*p14*p15*p25*p45 - p14*p23*p25**2
              + 2*p14**2*p15*p45 - p15*p23*p25**2) / (p13*p25*p45)
    result += p2k**2 * (2*p13*p15 - p23*p25) * p14 / (p13*p45)
    result += p3k*p4k * (-2*q2*p13*p15 + q2*p23*p25 - 2*p12*p14*p15
              + 2*p13*p15*p23 - p14*p23*p25 - 3*p15*p23*p25
              + 2*p15*p25*p45) / (p13*p45)
    result += p3k**2 * (-2*p12*p15 - p23*p25) * p14 / (p13*p45)
    result += p4k**2 * (2*p15*p23) / p45
    # KK terms commented out
    return result / (p15*p25*p34)

# ============================================================
# 4-parton matrix element
# ============================================================
def matfor(p):
    """Four-parton tree-level matrix element."""
    global CFSUB, CASUB, TFSUB, GGSUB, QQSUB, QPSUB
    if METYPE == 0:
        a = HF * (erta(p,1,2,3,4) + erta(p,2,1,3,4) + erta(p,1,2,4,3) + erta(p,2,1,4,3))
        b = HF * (ertb(p,1,2,3,4) + ertb(p,2,1,3,4) + ertb(p,1,2,4,3) + ertb(p,2,1,4,3))
        c = HF * (ertc(p,1,2,3,4) + ertc(p,2,1,3,4) + ertc(p,1,2,4,3) + ertc(p,2,1,4,3))
        dd = HF * (ertd(p,1,2,3,4) + ertd(p,2,1,4,3) + ertd(p,3,4,1,2) + ertd(p,4,3,2,1))
        ds = HF*HF * (ertd(p,2,1,3,4) + ertd(p,1,2,4,3) + ertd(p,3,4,2,1) + ertd(p,4,3,1,2))
        e = HF*HF * (erte(p,1,2,3,4) + erte(p,2,1,4,3) + erte(p,3,4,1,2) + erte(p,4,3,2,1)
                      + erte(p,2,1,3,4) + erte(p,1,2,4,3) + erte(p,3,4,2,1) + erte(p,4,3,1,2))
        CFSUB = a + b + e
        CASUB = c - (b + e) / 2
        TFSUB = dd + (ds - HF*dd) * ONF
        m = CF*CFSUB + CA*CASUB + NF*TR*TFSUB
        CFSUB /= (m * CF); CASUB /= (m * CF); TFSUB /= (m * CF)
        GGSUB = (CF*a + (CF - CA/2)*b + CA*c) / m
        QQSUB = (TR*(dd*HF + ds) + (CF - CA/2)*e) / m
        QPSUB = TR*(NF-1)*dd / m
        emsq = dot(p, 5, 5)
        m = m * 256 * PI**4 * CF / emsq
    elif METYPE == 1:
        emsq = dot(p, 5, 5)
        q6 = p[:, 5]  # electron momentum (Fortran P(1,6))
        a = 2*(leia(p,q6,1,2,3,4) + leia(p,q6,2,1,3,4) + leia(p,q6,1,2,4,3) + leia(p,q6,2,1,4,3)) + emsq/2*(
            erta(p,1,2,3,4) + erta(p,2,1,3,4) + erta(p,1,2,4,3) + erta(p,2,1,4,3))
        b = 2*(leib(p,q6,1,2,3,4) + leib(p,q6,2,1,3,4) + leib(p,q6,1,2,4,3) + leib(p,q6,2,1,4,3)) + emsq/2*(
            ertb(p,1,2,3,4) + ertb(p,2,1,3,4) + ertb(p,1,2,4,3) + ertb(p,2,1,4,3))
        c = 2*(leic(p,q6,1,2,3,4) + leic(p,q6,2,1,3,4) + leic(p,q6,1,2,4,3) + leic(p,q6,2,1,4,3)) + emsq/2*(
            ertc(p,1,2,3,4) + ertc(p,2,1,3,4) + ertc(p,1,2,4,3) + ertc(p,2,1,4,3))
        dd = 2*(leid(p,q6,1,2,3,4) + leid(p,q6,2,1,4,3) + leid(p,q6,3,4,1,2) + leid(p,q6,4,3,2,1)) + emsq/2*(
            ertd(p,1,2,3,4) + ertd(p,2,1,4,3) + ertd(p,3,4,1,2) + ertd(p,4,3,2,1))
        ds = 2*(leid(p,q6,2,1,3,4) + leid(p,q6,1,2,4,3) + leid(p,q6,3,4,2,1) + leid(p,q6,4,3,1,2)) + emsq/2*(
            ertd(p,2,1,3,4) + ertd(p,1,2,4,3) + ertd(p,3,4,2,1) + ertd(p,4,3,1,2))
        e = 2*(leie(p,q6,1,2,3,4) + leie(p,q6,2,1,4,3) + leie(p,q6,3,4,1,2) + leie(p,q6,4,3,2,1)
               + leie(p,q6,2,1,3,4) + leie(p,q6,1,2,4,3) + leie(p,q6,3,4,2,1) + leie(p,q6,4,3,1,2)) + emsq/2*(
            erte(p,1,2,3,4) + erte(p,2,1,4,3) + erte(p,3,4,1,2) + erte(p,4,3,2,1)
            + erte(p,2,1,3,4) + erte(p,1,2,4,3) + erte(p,3,4,2,1) + erte(p,4,3,1,2))
        a *= HF; b *= HF; c *= HF; dd *= HF; ds *= HF*HF; e *= HF*HF
        CFSUB = a + b + e
        CASUB = c - (b + e) / 2
        TFSUB = dd + (ds - HF*dd) * ONF
        m = CF*CFSUB + CA*CASUB + NF*TR*TFSUB
        CFSUB /= (m * CF); CASUB /= (m * CF); TFSUB /= (m * CF)
        GGSUB = (CF*a + (CF - CA/2)*b + CA*c) / m
        QQSUB = (TR*(dd*HF + ds) + (CF - CA/2)*e) / m
        QPSUB = TR*(NF-1)*dd / m
        m = m * 256 * PI**4 * CF / emsq
        m = m * FPAL2 * CA * CQ * 4 / emsq
    else:
        raise ValueError("Unknown METYPE in matfor")
    return m

# ============================================================
# Virtual corrections
# ============================================================
def rfunc(x, y):
    """R function used in ERTV and LEIV"""
    return (np.log(x)*np.log(y) - np.log(x)*np.log(1-x)
            - np.log(y)*np.log(1-y) + PISQ/6 - dilog(x) - dilog(y))

def virtwo(p):
    """Two-parton one-loop matrix element"""
    m = mattwo(p)
    v = m * CF * (PISQ - 8)
    sub = CF * (10 - PISQ)
    return v + m * sub

def ertv_func(p):
    """ERTV: finite virtual terms not proportional to tree-level.
    Returns the full ERTV value and sets CFSUB, CASUB."""
    global CFSUB, CASUB, TFSUB
    emsq = dot(p, 5, 5)
    y12 = 2*dot(p,1,2) / emsq
    y13 = 2*dot(p,1,3) / emsq
    y23 = 2*dot(p,2,3) / emsq
    l12 = np.log(y12); l13 = np.log(y13); l23 = np.log(y23)
    R = rfunc

    cf_part = (y12/(y12+y13) + y12/(y12+y23) + (y12+y23)/y13 + (y12+y13)/y23
               + l13*(4*y12**2 + 2*y12*y13 + 4*y12*y23 + y13*y23) / (y12+y23)**2
               + l23*(4*y12**2 + 2*y12*y23 + 4*y12*y13 + y13*y23) / (y12+y13)**2
               - 2*((y12**2 + (y12+y13)**2)/(y13*y23) * R(y12, y23)
                     + (y12**2 + (y12+y23)**2)/(y13*y23) * R(y12, y13)
                     + (y13**2 + y23**2)/(y13*y23*(y13+y23))
                     - 2*l12*(y12**2/(y13+y23)**2 + 2*y12/(y13+y23))))

    ca_part = (l13*y13/(y12+y23) + l23*y23/(y12+y13)
               + (y12**2 + (y12+y13)**2)/(y13*y23) * R(y12, y23)
               + (y12**2 + (y12+y23)**2)/(y13*y23) * R(y12, y13)
               + (y13**2 + y23**2)/(y13*y23*(y13+y23))
               - 2*l12*(y12**2/(y13+y23)**2 + 2*y12/(y13+y23))
               - R(y13, y23)*(y13/y23 + y23/y13 + 2*y12/(y13*y23)))

    TFSUB = 0.0
    result = CF*(CF*cf_part + CA*ca_part)
    CFSUB = cf_part / result
    CASUB = ca_part / result
    return 16*PISQ/emsq * result

def leiv_func(p, k):
    """LEIV: one-loop contracted with -K(mu)K(nu), non-tree-level part."""
    global CFSUB, CASUB, TFSUB
    emsq = dot(p, 5, 5)
    y12 = 2*dot(p,1,2)/emsq; y13 = 2*dot(p,1,3)/emsq; y23 = 2*dot(p,2,3)/emsq
    l12 = np.log(y12); l13 = np.log(y13); l23 = np.log(y23)
    R = rfunc

    # Decompose k = a*p1 + b*p2 + c*p3 + d*eps/Q^2
    p1k = _pkdot(p, k, 1); p2k = _pkdot(p, k, 2); p3k = _pkdot(p, k, 3)
    kk = k[3]**2 - k[2]**2 - k[1]**2 - k[0]**2
    a = (p3k*y12 + p2k*y13 - p1k*y23) / (y12*y13*emsq)
    b = (p1k*y23 + p3k*y12 - p2k*y13) / (y12*y23*emsq)
    c = (p2k*y13 + p1k*y23 - p3k*y12) / (y23*y13*emsq)
    d_arg = 4*(kk/emsq - a*b*y12 - a*c*y13 - b*c*y23) / (-y12*y13*y23)
    d = np.sqrt(max(0.0, d_arg))

    # CF contractions
    cf1 = (R(y13,y12)*y12 - R(y23,y12)*y12**2/y13
           - l12*y12*y13/(y13+y23)**2 - l23*y12 + y12/2*(y23-y13)/(y23+y13))
    ca1 = (-R(y13,y12)*y12/2 + R(y23,y12)*y12**2/y13/2 + R(y23,y13)*y12/2
           + l12*y12*y13/(y13+y23)**2/2 - y12*y23/(y23+y13)/2)
    cf2 = (R(y23,y12)*y12 - R(y13,y12)*y12**2/y23
           - l12*y12*y23/(y13+y23)**2 - l13*y12 + y12/2*(y13-y23)/(y13+y23))
    ca2 = (-R(y23,y12)*y12/2 + R(y13,y12)*y12**2/y23/2 + R(y23,y13)*y12/2
           + l12*y12*y23/(y13+y23)**2/2 - y12*y13/(y13+y23)/2)
    cf3 = (R(y13,y12)*y12 + R(y23,y12)*y12 - 2*l12*y12
           - l13*y12*y23/2/(y12+y23)**2*(1+y12+y23)
           - l23*y12*y13/2/(y12+y13)**2*(1+y12+y13)
           - y12/2*(y13/(y12+y13) + y23/(y12+y23)))
    ca3 = (-R(y13,y12)*y12/2 - R(y23,y12)*y12/2 + R(y23,y13)*y12
           + l12*y12 + l13*y12*y13/(y12+y23)/2 + l23*y12*y23/(y12+y13)/2)
    cf4 = (R(y13,y12)*y12/4/y23*(y12 - y12**2 - y12*y23 + 2*y12**2*y23
                                   + 2*y12*y23**2 + y23**3)
           + R(y23,y12)*y12/4/y13*(y12 - y12**2 - y12*y13 + 2*y12**2*y13
                                    + 2*y12*y13**2 + y13**3)
           + l12*y12**2/4/(y13+y23)*(y13+y23-2*y13*y23)
           - l13*y12/8/(y12+y23)*y13*(y12+y13)*(y23-2*y12)
           - l23*y12/8/(y12+y13)*y23*(y12+y23)*(y13-2*y12)
           + y12/8*(y13+y23-2*y13*y23))
    ca4 = (-R(y13,y12)*y12/8/y23*(y12 - y12**2 - y12*y23 + 2*y12**2*y23
                                    + 2*y12*y23**2 + y23**3)
           - R(y23,y12)*y12/8/y13*(y12 - y12**2 - y12*y13 + 2*y12**2*y13
                                    + 2*y12*y13**2 + y13**3)
           + R(y13,y23)*y12/8*((1-y13)**2 + (1-y23)**2)
           - l12*y12**2/8/(y13+y23)*(y13+y23-2*y13*y23)
           - l13*y12/8*y13*(y12+y13) - l23*y12/8*y23*(y12+y23)
           - y12/8*(y13+y23-2*y13*y23))

    cf_tot = (a-b)*(a-c)*cf1 + (b-c)*(b-a)*cf2 + (c-a)*(c-b)*cf3 + d*d*cf4
    ca_tot = (a-b)*(a-c)*ca1 + (b-c)*(b-a)*ca2 + (c-a)*(c-b)*ca3 + d*d*ca4
    TFSUB = 0.0
    result = CF*(CF*cf_tot + CA*ca_tot)
    CFSUB = cf_tot / result
    CASUB = ca_tot / result
    return 16*PISQ*result

def virthr(p):
    """Three-parton one-loop matrix element"""
    global CFSUB, CASUB, TFSUB, GGSUB, QQSUB, QPSUB
    emsq = dot(p, 5, 5)
    y12 = 2*dot(p,1,2)/emsq; y13 = 2*dot(p,1,3)/emsq; y23 = 2*dot(p,2,3)/emsq
    l12 = np.log(y12); l13 = np.log(y13); l23 = np.log(y23)
    m = matthr(p)

    if METYPE == 0:
        cftot = m * (HF*PISQ*2 - 8 - l12**2)
        catot = m * (HF*PISQ + HF*(l12**2 - l13**2 - l23**2))
        tftot = 0.0
        tot = ertv_func(p)
        cftot += CF*CFSUB*tot
        catot += CF*CASUB*tot
        tftot += CF*TFSUB*tot
    elif METYPE == 1:
        cftot = m * (HF*PISQ*2 - 8 - l12**2)
        catot = m * (HF*PISQ + HF*(l12**2 - l13**2 - l23**2))
        tftot = 0.0
        tot = (FPAL2*CA*CQ*4/emsq) * (2*leiv_func(p, p[:, 5]))
        cftot += CF*CFSUB*tot
        catot += CF*CASUB*tot
        tftot += CF*TFSUB*tot
        tot = (FPAL2*CA*CQ*4/emsq) * (emsq/2 * ertv_func(p))
        cftot += CF*CFSUB*tot
        catot += CF*CASUB*tot
        tftot += CF*TFSUB*tot
    else:
        raise ValueError("Unknown METYPE in virthr")

    # Subtraction terms
    cftot += m * (-HF*PISQ*2 + 10 + l12**2 - 3.0/2*(2*l12))
    catot += m * (-HF*PISQ + 50.0/9 - HF*(l12**2 - l13**2 - l23**2)
                  - HF*(11.0/6)*(l13+l23) - 3.0/2*(HF*(l13+l23-2*l12)))
    tftot += m * (-16.0/9 - HF*(-2.0/3)*(l13+l23))

    v = CF*cftot + CA*catot + TR*NF*tftot
    CFSUB = cftot / (CF*v)
    CASUB = catot / (CF*v)
    TFSUB = tftot / (CF*v)
    GGSUB = CF*(CF*CFSUB + CA*CASUB)
    QQSUB = CF*TR*TFSUB
    QPSUB = CF*TR*(NF-1)*TFSUB
    return v

# ============================================================
# Subtraction terms
# ============================================================
SUBTHR_IPERM = [[1,3,2], [2,3,1]]  # 1-based
SUBTHR_IJF = [1, 2]
SUBTHR_KF = [2, 1]

def subthr(perm, p):
    """3-parton subtraction. Returns (q, s, jac).
    If perm < 0, only compute kinematics and jacobian (no ME)."""
    global CFSUB, CASUB, TFSUB, GGSUB, QQSUB, QPSUB
    ap = abs(perm)
    if ap > NPERM3 or ap == 0:
        raise ValueError("PERM too big in subthr")

    idx = SUBTHR_IPERM[ap-1]
    i, j, k = idx[0], idx[1], idx[2]
    ijf = SUBTHR_IJF[ap-1]
    kf = SUBTHR_KF[ap-1]

    emsq = 2*(dot(p,i,j) + dot(p,j,k) + dot(p,k,i))
    if emsq <= 0:
        raise SkipEvent("SUBTHR: emsq <= 0")
    den = 2.0 / emsq
    y = dot(p,i,j) * den
    if y <= 0 or y >= 1:
        raise SkipEvent("SUBTHR: y out of range")
    zi = dot(p,i,k) * den
    if zi <= 0 or zi >= 1:
        raise SkipEvent("SUBTHR: zi out of range")
    zj = dot(p,j,k) * den
    if zj <= 0 or zj >= 1:
        raise SkipEvent("SUBTHR: zj out of range")
    oy = 1.0 / (1 - y)
    zti = zi * oy

    q = np.zeros((4, 7))
    for m in range(4):
        q[m, ijf-1] = p[m, i-1] + p[m, j-1] - y*oy*p[m, k-1]
        q[m, kf-1] = oy * p[m, k-1]
        q[m, 4] = p[m, 4]
        q[m, 5] = p[m, 5]
        q[m, 6] = p[m, 6]

    jac = jactwo(q)
    jac = jac / (4*NPOW1**2*(1-zi)*(1-zj)*y**XPOW1) * (2-zi-zj)
    jac = jac / 2  # a priori channel weight

    if perm < 0:
        return q, 0.0, jac

    s = mattwo(q)
    s = CF * s * (2/(1-zti*(1-y)) - (1+zti))
    den_val = 1.0 / (y * emsq)
    s = s * 16 * PISQ * den_val
    return q, s, jac

SUBFOR_IPERM = [
    [1,3,2,4], [1,3,4,2], [1,4,2,3], [1,4,3,2],
    [2,4,1,3], [2,4,3,1], [2,3,1,4], [2,3,4,1],
    [3,4,1,2], [3,4,2,1]
]
SUBFOR_IJF = [1,1,1,1,2,2,2,2,3,3]
SUBFOR_KF = [2,3,2,3,1,3,1,3,1,2]
SUBFOR_LF = [3,2,3,2,3,1,3,1,2,1]

def subfor(perm, p):
    """4-parton subtraction. Returns (q, s, jac, keep_flag)."""
    global CFSUB, CASUB, TFSUB, GGSUB, QQSUB, QPSUB
    keep = False
    ap = abs(perm)
    if ap > NPERM4 or ap == 0:
        raise ValueError("PERM too big in subfor")

    idx = SUBFOR_IPERM[ap-1]
    i, j, k, l = idx[0], idx[1], idx[2], idx[3]
    ijf = SUBFOR_IJF[ap-1]
    kf_val = SUBFOR_KF[ap-1]
    lf_val = SUBFOR_LF[ap-1]

    emsq = 2*(dot(p,i,j) + dot(p,j,k) + dot(p,k,i))
    if emsq <= 0:
        raise SkipEvent("SUBFOR: emsq <= 0")
    den = 2.0 / emsq
    y = dot(p,i,j) * den
    if y <= 0 or y >= 1:
        raise SkipEvent("SUBFOR: y out of range")
    zi = dot(p,i,k) * den
    if zi <= 0 or zi >= 1:
        raise SkipEvent("SUBFOR: zi out of range")
    zj = dot(p,j,k) * den
    if zj <= 0 or zj >= 1:
        raise SkipEvent("SUBFOR: zj out of range")
    oy = 1.0 / (1 - y)
    zti = zi * oy
    ztj = zj * oy

    q = np.zeros((4, 7))
    for m in range(4):
        q[m, ijf-1] = p[m, i-1] + p[m, j-1] - y*oy*p[m, k-1]
        q[m, kf_val-1] = oy * p[m, k-1]
        q[m, lf_val-1] = p[m, l-1]
        q[m, 4] = p[m, 4]
        q[m, 5] = p[m, 5]
        q[m, 6] = p[m, 6]

    # Check cutoffs on q
    qusq = dot(q, 5, 5)
    ox1 = 2*dot(q, 2, 3) / qusq
    ox2 = 2*dot(q, 1, 3) / qusq
    if ox1 < CUTOFF or ox2 < CUTOFF or 1-ox1-ox2 < CUTOFF:
        raise SkipEvent("SUBFOR: cutoff on Q")
    if ox1 < CUTUP or ox2 < CUTUP or 1-ox1-ox2 < CUTUP:
        keep = True

    # Jacobian
    jac = 0.0
    for m_perm in range(1, NPERM3+1):
        _, _, jtmp = subthr(-m_perm, q)
        jac += jtmp

    if ap <= 8:
        jac = jac / (2*NPOW2**2*(1-zi)*y**XPOW2)
    else:
        jac = jac / (4*NPOW2**2*(1-zi)*(1-zj)*y**XPOW2) * (2-zi-zj)
    jac = jac * qusq / emsq
    jac = jac / 12
    if ap > 8:
        jac = jac * 2

    if perm < 0:
        return q, 0.0, jac, keep

    # Calculate splitting function weights
    if perm <= 8:
        s1 = matthr(q)
        s1 = s1 * (2/(1-zti*(1-y)) - (1+zti))
        if kf_val == 3:
            s1 = s1 * HF * CA
        else:
            s1 = s1 * (CF - HF*CA)
        # Permute Q
        if perm <= 4:
            # Cyclic: 1->2->3->1
            for m in range(4):
                t = q[m, 0]
                q[m, 0] = q[m, 1]
                q[m, 1] = q[m, 2]
                q[m, 2] = t
        else:
            # Swap 2 and 3
            for m in range(4):
                q[m, 1], q[m, 2] = q[m, 2], q[m, 1]
    else:
        s1 = 0.0

    # Gluon decay weight
    den_val = 1.0 / (y * emsq)
    s2 = matthr(q)
    v = np.zeros(4)
    for m in range(4):
        v[m] = zti * p[m, i-1] - ztj * p[m, j-1]
    vv = -zti * ztj * y * emsq
    s3 = conthr(q, v, vv)
    s3 = 4 * zti * ztj * s3

    if perm <= 8:
        s2 = s2 - s3
        if (perm - 1) % 4 <= 1:
            s2 = s2 * HF * TR * (NF - HF) * 2
        else:
            s2 = s2 * HF * TR
    else:
        s2 = s2 * (2/(1-zti*(1-y)) + 2/(1-ztj*(1-y)) - 4) + s3
        s2 = s2 * HF * CA

    # Symmetry factors
    s1 = s1 / 2
    if perm <= 8:
        s2 = s2 / 4
    else:
        s2 = s2 / 2

    s = (s1 + s2) * 16 * PISQ * den_val

    # Color decomposition
    if perm <= 8:
        CASUB = s1 / (s1 + s2)
        TFSUB = (1 - CASUB) / (TR * CF) * ONF
        if kf_val == 3:
            CFSUB = 0.0
            CASUB = CASUB / (CA * CF)
        else:
            CFSUB = CASUB / ((CF - CA/2) * CF)
            CASUB = CASUB / ((CA - 2*CF) * CF)
    else:
        CASUB = 1.0 / (CA * CF)
        CFSUB = 0.0
        TFSUB = 0.0

    return q, s, jac, keep

# ============================================================
# Observables
# ============================================================
def calc_thrust(p, n):
    """Calculate thrust for n partons"""
    if n == 4:
        t = 0.0
        for k in range(2, n+1):
            for j in range(1, k):
                ta = np.array([
                    p[1,j-1]*p[2,k-1] - p[2,j-1]*p[1,k-1],
                    p[2,j-1]*p[0,k-1] - p[0,j-1]*p[2,k-1],
                    p[0,j-1]*p[1,k-1] - p[1,j-1]*p[0,k-1]
                ])
                pt = np.zeros(3)
                for i in range(1, n+1):
                    if i != j and i != k:
                        dp = p[0,i-1]*ta[0] + p[1,i-1]*ta[1] + p[2,i-1]*ta[2]
                        if dp >= 0:
                            pt += p[:3, i-1]
                        else:
                            pt -= p[:3, i-1]
                for combo in range(4):
                    sj = 1 if combo < 2 else -1
                    sk = 1 if combo % 2 == 0 else -1
                    pc = pt + sj*p[:3, j-1] + sk*p[:3, k-1]
                    tl = np.sum(pc**2)
                    if tl > t:
                        t = tl
        ors = np.sqrt(1.0 / dot(p, 5, 5))
        t = np.sqrt(t) * ors
    else:
        ors = np.sqrt(1.0 / dot(p, 5, 5))
        e1 = dot(p, 1, 5) * ors
        e2 = dot(p, 2, 5) * ors
        e3 = dot(p, 3, 5) * ors
        t = max(e1, e2, e3) * ors * 2
    return t

def calchjm(p, n, ors):
    """Calculate Heavy Jet Mass parameter rho"""
    s = p[3, 4]**2
    taxis = np.zeros(3)
    if n <= 3:
        # For N<=3, thrust axis is along highest-energy parton
        # (same as main thrust calculation for N=3)
        emax = 0.0
        imax = 0
        for i in range(n):
            if p[3, i] > emax:
                emax = p[3, i]
                imax = i
        tnorm = np.sqrt(p[0,imax]**2 + p[1,imax]**2 + p[2,imax]**2)
        taxis[0] = p[0,imax]/tnorm
        taxis[1] = p[1,imax]/tnorm
        taxis[2] = p[2,imax]/tnorm
    else:
        # For N>=4, find thrust axis using all 4 sign combinations
        # (same algorithm as main thrust calculation for N=4)
        tmax = 0.0
        for k in range(2, n+1):
            for j in range(1, k):
                ta = np.array([
                    p[1,j-1]*p[2,k-1] - p[2,j-1]*p[1,k-1],
                    p[2,j-1]*p[0,k-1] - p[0,j-1]*p[2,k-1],
                    p[0,j-1]*p[1,k-1] - p[1,j-1]*p[0,k-1]
                ])
                pt = np.zeros(3)
                for i in range(1, n+1):
                    if i != j and i != k:
                        dp = p[0,i-1]*ta[0] + p[1,i-1]*ta[1] + p[2,i-1]*ta[2]
                        if dp >= 0:
                            pt += p[:3, i-1]
                        else:
                            pt -= p[:3, i-1]
                pj = p[:3, j-1]
                pk = p[:3, k-1]
                pc = np.array([
                    pt + pj + pk,
                    pt + pj - pk,
                    pt - pj + pk,
                    pt - pj - pk
                ])
                for i in range(4):
                    tl = np.sum(pc[i]**2)
                    if tl > tmax:
                        tmax = tl
                        taxis = pc[i].copy()
        tnorm = np.sqrt(np.sum(taxis**2))
        if tnorm > 0:
            taxis /= tnorm
    # Divide into hemispheres using thrust axis
    ph1 = np.zeros(4); ph2 = np.zeros(4)
    for i in range(1, n+1):
        dp = p[0,i-1]*taxis[0] + p[1,i-1]*taxis[1] + p[2,i-1]*taxis[2]
        if dp >= 0:
            ph1 += p[:, i-1]
        else:
            ph2 += p[:, i-1]
    m1sq = ph1[3]**2 - ph1[0]**2 - ph1[1]**2 - ph1[2]**2
    m2sq = ph2[3]**2 - ph2[0]**2 - ph2[1]**2 - ph2[2]**2
    return max(m1sq, m2sq) / s

def calccp(p, n, ors):
    """Calculate C-parameter"""
    psum = 0.0
    for i in range(1, n+1):
        psum += np.sqrt(p[0,i-1]**2 + p[1,i-1]**2 + p[2,i-1]**2)
    theta = np.zeros((3, 3))
    for k in range(1, n+1):
        pmag = np.sqrt(p[0,k-1]**2 + p[1,k-1]**2 + p[2,k-1]**2)
        if pmag > 0:
            for i in range(3):
                for j in range(3):
                    theta[i, j] += p[i, k-1] * p[j, k-1] / pmag
    theta /= psum
    # C = 3*(1 - Tr(Theta^2))/2  where Tr(Theta)=1
    trsq = np.sum(theta * theta)  # Tr(Theta^2) = sum_ij Theta_ij^2
    cp = 1.5 * (1.0 - trsq)
    return max(0.0, min(1.0, cp))

# ============================================================
# Histogram class
# ============================================================
class Histograms:
    def __init__(self):
        self.hists = {}

    def book(self, hid, name, nbins, xmin, xmax):
        self.hists[hid] = {
            'name': name, 'nbins': nbins, 'xmin': xmin, 'xmax': xmax,
            'bins': np.zeros(nbins), 'overflow': 0.0, 'underflow': 0.0
        }

    def fill(self, hid, x, w):
        h = self.hists[hid]
        if x < h['xmin']:
            h['underflow'] += w
        elif x >= h['xmax']:
            h['overflow'] += w
        else:
            b = int((x - h['xmin']) / (h['xmax'] - h['xmin']) * h['nbins'])
            b = min(b, h['nbins'] - 1)
            h['bins'][b] += w

    def scale(self, hid, factor):
        h = self.hists[hid]
        h['bins'] *= factor
        h['overflow'] *= factor
        h['underflow'] *= factor

    def write(self, hid, filename):
        h = self.hists[hid]
        dx = (h['xmax'] - h['xmin']) / h['nbins']
        with open(filename, 'w') as f:
            f.write(f"# {h['name']}\n")
            for i in range(h['nbins']):
                x = h['xmin'] + (i + 0.5) * dx
                f.write(f"{x:.6e} {h['bins'][i]/dx:.6e}\n")

# ============================================================
# DEMO analysis routine
# ============================================================
class DemoAnalysis:
    def __init__(self, nbins):
        self.nbins = nbins
        self.csum = np.zeros(12)
        self.csqr = np.zeros(12)
        self.cs = np.zeros(12)
        self.histograms = Histograms()
        self._initialize()

    def _initialize(self):
        nb = self.nbins
        for i in range(1, 10):
            if i <= 4:
                self.histograms.book(i, f'(1-T) h{i}', nb, 0.5, 1.0)
                self.histograms.book(i+10, f'(1-T) h{i+10}', nb, 0.5, 1.0)
            elif i <= 8:
                self.histograms.book(i, f'T h{i}', nb, 0.5, 1.0)
                self.histograms.book(i+10, f'T h{i+10}', nb, 0.5, 1.0)
            else:
                self.histograms.book(i, f'(1-T) HI-RES', nb, 0.9, 1.0)
                self.histograms.book(i+10, f'(1-T) HI-RES', nb, 0.9, 1.0)
        self.histograms.book(20, 'RHO (HJM)', nb, 0.0, 0.5)
        self.histograms.book(30, 'RHO (HJM)', nb, 0.0, 0.5)
        self.histograms.book(21, 'C-PARAMETER', nb, 0.0, 1.0)
        self.histograms.book(31, 'C-PARAMETER', nb, 0.0, 1.0)
        self.histograms.book(40, 'HJM CF', nb, 0.0, 0.5)
        self.histograms.book(41, 'HJM CA', nb, 0.0, 0.5)
        self.histograms.book(42, 'HJM TR', nb, 0.0, 0.5)
        self.histograms.book(50, 'HJM CF NLO', nb, 0.0, 0.5)
        self.histograms.book(51, 'HJM CA NLO', nb, 0.0, 0.5)
        self.histograms.book(52, 'HJM TR NLO', nb, 0.0, 0.5)
        self.histograms.book(43, 'CP CF', nb, 0.0, 1.0)
        self.histograms.book(44, 'CP CA', nb, 0.0, 1.0)
        self.histograms.book(45, 'CP TR', nb, 0.0, 1.0)
        self.histograms.book(53, 'CP CF NLO', nb, 0.0, 1.0)
        self.histograms.book(54, 'CP CA NLO', nb, 0.0, 1.0)
        self.histograms.book(55, 'CP TR NLO', nb, 0.0, 1.0)

    def __call__(self, n, na, itype, p, weight):
        """Main analysis callback"""
        if n == 0:
            for i in range(12):
                self.csum[i] += self.cs[i]
                self.csqr[i] += self.cs[i]**2
                self.cs[i] = 0.0
            return

        os_val = 1.0 / dot(p, 5, 5)
        ors = np.sqrt(os_val)

        if na == 0:
            self.cs[0] += weight
        if na == 1:
            self.cs[1] += weight
        if n < 3:
            return

        ordr = 20 - 10*na  # ord=20 for na=0, 10 for na=1, 0 for na=2

        # Calculate thrust and HJM inline, tracking hemisphere assignment
        s_val = dot(p, 5, 5)
        if n == 4:
            tmax = 0.0
            bsign = [0]*n
            for k in range(2, n+1):
                for j in range(1, k):
                    ta = [
                        p[1,j-1]*p[2,k-1] - p[2,j-1]*p[1,k-1],
                        p[2,j-1]*p[0,k-1] - p[0,j-1]*p[2,k-1],
                        p[0,j-1]*p[1,k-1] - p[1,j-1]*p[0,k-1]
                    ]
                    pt = [0.0, 0.0, 0.0]
                    csign = [0]*n
                    for i in range(1, n+1):
                        if i != j and i != k:
                            dp = p[0,i-1]*ta[0] + p[1,i-1]*ta[1] + p[2,i-1]*ta[2]
                            if dp >= 0:
                                pt[0] += p[0,i-1]; pt[1] += p[1,i-1]; pt[2] += p[2,i-1]
                                csign[i-1] = 1
                            else:
                                pt[0] -= p[0,i-1]; pt[1] -= p[1,i-1]; pt[2] -= p[2,i-1]
                                csign[i-1] = -1
                    for combo in range(4):
                        sj = 1 if combo < 2 else -1
                        sk = 1 if combo % 2 == 0 else -1
                        pc = [pt[0]+sj*p[0,j-1]+sk*p[0,k-1],
                              pt[1]+sj*p[1,j-1]+sk*p[1,k-1],
                              pt[2]+sj*p[2,j-1]+sk*p[2,k-1]]
                        tl = pc[0]**2 + pc[1]**2 + pc[2]**2
                        if tl > tmax:
                            tmax = tl
                            bsign = list(csign)
                            bsign[j-1] = sj
                            bsign[k-1] = sk
            t_val = np.sqrt(tmax) * np.sqrt(1.0/s_val)
            # Compute HJM from tracked hemisphere using dot products
            m1sq = 0.0; m2sq = 0.0
            for i in range(n):
                for ll in range(i+1, n):
                    if bsign[i] >= 0 and bsign[ll] >= 0:
                        m1sq += 2*dot(p, i+1, ll+1)
                    elif bsign[i] < 0 and bsign[ll] < 0:
                        m2sq += 2*dot(p, i+1, ll+1)
            rho = max(m1sq, m2sq) / s_val
        else:
            e1 = dot(p, 1, 5) * ors
            e2 = dot(p, 2, 5) * ors
            e3 = dot(p, 3, 5) * ors
            t_val = max(e1, e2, e3) * ors * 2
            rho = 1 - t_val  # For N=3, rho = 1-T exactly

        # Fill thrust histograms
        self.histograms.fill(1 + ordr, t_val, (1-t_val)*weight*100)
        self.histograms.fill(2 + ordr, t_val, (1-t_val)*weight*CFSUB*100)
        self.histograms.fill(3 + ordr, t_val, (1-t_val)*weight*CASUB*100)
        self.histograms.fill(4 + ordr, t_val, (1-t_val)*weight*TFSUB*100)
        self.histograms.fill(5 + ordr, t_val, weight*100)
        self.histograms.fill(6 + ordr, t_val, weight*CFSUB*100)
        self.histograms.fill(7 + ordr, t_val, weight*CASUB*100)
        self.histograms.fill(8 + ordr, t_val, weight*TFSUB*100)
        self.histograms.fill(9 + ordr, t_val, (1-t_val)*weight*100)

        # HJM (rho already computed inline with thrust above)
        if ordr == 10:
            self.histograms.fill(30, rho, rho*weight*100)
            self.histograms.fill(50, rho, rho*weight*CFSUB*100)
            self.histograms.fill(51, rho, rho*weight*CASUB*100)
            self.histograms.fill(52, rho, rho*weight*TFSUB*100)
        if ordr == 0:
            self.histograms.fill(20, rho, rho*weight*100)
            self.histograms.fill(40, rho, rho*weight*CFSUB*100)
            self.histograms.fill(41, rho, rho*weight*CASUB*100)
            self.histograms.fill(42, rho, rho*weight*TFSUB*100)

        # C-parameter
        cp = calccp(p, n, ors)
        if ordr == 10:
            self.histograms.fill(31, cp, cp*weight*100)
            self.histograms.fill(53, cp, cp*weight*CFSUB*100)
            self.histograms.fill(54, cp, cp*weight*CASUB*100)
            self.histograms.fill(55, cp, cp*weight*TFSUB*100)
        if ordr == 0:
            self.histograms.fill(21, cp, cp*weight*100)
            self.histograms.fill(43, cp, cp*weight*CFSUB*100)
            self.histograms.fill(44, cp, cp*weight*CASUB*100)
            self.histograms.fill(45, cp, cp*weight*TFSUB*100)

        # Cross-section moments
        if ordr == 0:
            self.cs[2] += (1-t_val)*weight
            self.cs[3] += (1-t_val)*weight*CFSUB
            self.cs[4] += (1-t_val)*weight*CASUB
            self.cs[5] += (1-t_val)*weight*TFSUB
            self.cs[6] += weight
            self.cs[7] += weight*CFSUB
            self.cs[8] += weight*CASUB
            self.cs[9] += weight*TFSUB
            self.cs[10] += weight

    def finalize(self, nev):
        sf = self.csum[0]
        if sf != 0:
            for i in range(1, 10):
                self.histograms.scale(i, 1.0/sf)
                self.histograms.scale(10+i, 1.0/sf)
            self.histograms.scale(20, 1.0/sf)
            self.histograms.scale(30, 1.0/sf)
            self.histograms.scale(21, 1.0/sf)
            self.histograms.scale(31, 1.0/sf)
            for hid in [40,41,42,50,51,52,43,44,45,53,54,55]:
                self.histograms.scale(hid, 1.0/sf)
            for i in range(11):
                self.csum[i+1] /= sf
                self.csqr[i+1] /= sf**2

        names = ['sigma_0', 'sigma_1',
                 '(1-T) ALL', '(1-T) CF', '(1-T) CA', '(1-T) TR',
                 'T ALL', 'T CF', 'T CA', 'T TR',
                 '(1-T) HI-RES', 'T HI-RES']

        print("\nResults:")
        for i in range(12):
            sqr_val = self.csqr[i] - self.csum[i]**2 / nev
            err = np.sign(sqr_val) * np.sqrt(abs(sqr_val))
            print(f"  {names[i]:<20s} {self.csum[i]:15.5f}    +-  {err:15.5f}")

# ============================================================
# Main EVENT2 routine
# ============================================================
def event2(nev, em, nfl):
    global PI, PISQ, HF, CA, CF, TR, NF, ONF, CQ, FPAL2, NRM, METYPE
    global CUTOFF, CUTUP, NPOW1, NPOW2, XPOW1, XPOW2, COSP, COSM, COSZ
    global CFSUB, CASUB, TFSUB, GGSUB, QQSUB, QPSUB

    PI = np.pi; PISQ = PI**2; HF = 0.5
    CA = 3; CF = (CA**2-1)/(2*CA); TR = HF
    NF = nfl
    ONF = 1.0/NF if NF != 0 else 1.0
    nd = int((NF+1)/2)
    nu = int(NF/2)
    qd = -1.0/3; qu = qd + 1
    CQ = nd*qd**2 + nu*qu**2
    aem = 1.0/128
    FPAL2 = (4*PI*aem)**2
    CUTOFF = 1e-12; CUTUP = 1.0
    METYPE = 1
    NRM = 389385.0 if METYPE == 1 else 16*PI*em**2
    NPOW1 = 2; NPOW2 = 2
    XPOW1 = 1-1.0/NPOW1; XPOW2 = 1-1.0/NPOW2
    COSP = 1; COSM = 1; COSZ = 0

    print(f"\n This is EVENT2, a program for calculating jet quantities")
    print(f" in e+e- annihilation to next-to-leading order in alpha_s")
    print(f" If you use this program, please reference:")
    print(f" S.Catani & M.H.Seymour, Phys. Lett. B378 (1996) 287.")
    print(f"\n Written by Mike Seymour, January 1996")
    print(f" Version 0.3, November 1997")
    print(f" Python port 2025\n")
    print(f" NEV= {nev:10d}")

    demo = DemoAnalysis(100)
    p = np.zeros((4, 7))

    for iev in range(1, nev+1):
        if iev % 10000 == 0:
            print(f"  Event {iev}/{nev}", end='\r', flush=True)

        try:
            CFSUB = 1.0; CASUB = 0.0; TFSUB = 0.0
            GGSUB = 0.0; QQSUB = 0.0; QPSUB = 0.0

            # 2-parton
            wtwo = gentwo(em, p)
            jtwo = jactwo(p)
            mtwo = mattwo(p)
            weight = NRM * mtwo * wtwo / jtwo / nev
            demo(2, 0, 0, p, weight)

            if CUTUP >= 1:
                vtwo = virtwo(p)
                weight = NRM * vtwo * wtwo / jtwo / nev
                demo(2, 1, 2, p, weight)

            # Save 2-parton state for 3- and 4-parton generation
            p_save2 = p.copy()

            # 3-parton
            try:
                wthr, keep3 = genthr(p)
            except SkipEvent:
                demo(0, 0, 0, p, 0.0)
                continue

            # Subtraction (always computed)
            jthr = 0.0
            q3 = np.zeros((NPERM3, 4, 7))
            sthr = np.zeros(NPERM3)
            try:
                for j in range(NPERM3):
                    q_tmp, s_tmp, j_tmp = subthr(j+1, p)
                    q3[j] = q_tmp
                    sthr[j] = s_tmp
                    jthr += j_tmp
            except SkipEvent:
                demo(0, 0, 0, p, 0.0)
                continue

            if keep3:
                mthr = matthr(p)
                weight = NRM * mthr * wtwo * wthr / jthr / nev
                demo(3, 1, 0, p, weight)

                for j in range(NPERM3):
                    CFSUB = 1.0; CASUB = 0.0; TFSUB = 0.0  # reset before filling
                    weight = -NRM * sthr[j] * wtwo * wthr / jthr / nev
                    demo(2, 1, 1, q3[j], weight)

                vthr = virthr(p)
                weight = NRM * vthr * wtwo * wthr / jthr / nev
                demo(3, 2, 2, p, weight)

            # 4-parton (generated from current 3-parton state)
            try:
                wfor, keep4 = genfor(p)
            except SkipEvent:
                demo(0, 0, 0, p, 0.0)
                continue

            jfor = 0.0
            q4 = np.zeros((NPERM4, 4, 7))
            sfor_arr = np.zeros(NPERM4)
            subs = np.zeros((6, NPERM4))
            try:
                for j in range(NPERM4):
                    q_tmp, s_tmp, j_tmp, keep_tmp = subfor(j+1, p)
                    q4[j] = q_tmp
                    sfor_arr[j] = s_tmp
                    jfor += j_tmp
                    subs[0, j] = CFSUB
                    subs[1, j] = CASUB
                    subs[2, j] = TFSUB
                    subs[3, j] = GGSUB
                    subs[4, j] = QQSUB
                    subs[5, j] = QPSUB
                    if keep_tmp:
                        keep4 = True
            except SkipEvent:
                demo(0, 0, 0, p, 0.0)
                continue

            if keep4:
                mfor = matfor(p)
                weight = NRM * mfor * wtwo * wthr * wfor / jfor / nev
                demo(4, 2, 0, p, weight)

                for j in range(NPERM4):
                    CFSUB = subs[0, j]
                    CASUB = subs[1, j]
                    TFSUB = subs[2, j]
                    GGSUB = subs[3, j]
                    QQSUB = subs[4, j]
                    QPSUB = subs[5, j]
                    weight = -NRM * sfor_arr[j] * wtwo * wthr * wfor / jfor / nev
                    demo(3, 2, 1, q4[j], weight)

            demo(0, 0, 0, p, 0.0)

        except SkipEvent:
            demo(0, 0, 0, p, 0.0)
            continue

    print(f"  Event {nev}/{nev}")
    demo.finalize(nev)

    # Write histograms
    import os
    os.makedirs('data', exist_ok=True)
    for hid in [1, 2, 3, 4, 5, 9, 20, 21, 40, 41, 42, 43, 44, 45]:
        demo.histograms.write(hid, f"data/py_histogram_{hid}.dat")
    for hid in [11, 12, 13, 14, 15, 19, 30, 31, 50, 51, 52, 53, 54, 55]:
        demo.histograms.write(hid, f"data/py_histogram_{hid}.dat")

    return demo

# ============================================================
# Main
# ============================================================
if __name__ == '__main__':
    nev = 100000
    if len(sys.argv) > 1:
        nev = int(sys.argv[1])
    em = 91.1876
    nf = 5
    nbins = 1000
    demo = event2(nev, em, nf)
