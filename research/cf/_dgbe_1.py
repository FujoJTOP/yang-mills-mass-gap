# -*- coding: utf-8 -*-
"""DG-BE first gate: exact c_def of one plaquette defect (q_P = -1).

Block (NOT a lattice model):
  4 links U_i in SU(2), 12 link parameters; gauge group at the 4 corners acts
  with dim 9 on them => 3 physical (harmonic) directions.
  V(U) = beta*(1 - q_P),  q_P = (1/2) tr(U1 U2 U3 U4).

Two conventions are reported (Chief item 4):
  (I)  link-space covariant Hessian (left-invariant frame, product metric),
       restricted to the gauge-orthogonal complement  -> per-link curvature.
  (II) holonomy coordinate chart W = -exp(psi.T) at W = -1 (geodesic normal),
       raw 3x3 Hessian d^2/dpsi^2 -> differs from (I) by the metric factor 4.

High precision: mpmath, 50 dps; central differences + Richardson; analytic
cross-check.
"""
import numpy as np
import mpmath as mp
mp.mp.dps = 50

import io, sys, time
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
OUT = open("research/cf/_dgbe_1.out", "w", encoding="utf-8")

def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.write(s + "\n"); OUT.flush(); print(s)

t0 = time.time()
P("BLOCK GATE (4-link plaquette block, not a lattice model):")
P("  #links = 4 ; #link params = 4*3 = 12 ; gauge orbit dim = 9 ; physical = 12-9 = 3")
N_LINK = 4; N_PAR = 3; N_TOT = 12; N_GAUGE = 9; N_PHYS = 3
assert N_TOT - N_GAUGE == N_PHYS
P("  #plaquettes = 1 ; action V = beta*(1-q_P), q_P = (1/2)tr(U1U2U3U4)")
P("EST PEAK: 0.0001 GB  (2x2 complex matrices + 12x12 Hessian)")
P("")

I2 = mp.matrix([[1, 0], [0, 1]])
sx = mp.matrix([[0, 1], [1, 0]])
sy = mp.matrix([[0, -1j], [1j, 0]])
sz = mp.matrix([[1, 0], [0, -1]])
PAULI = [sx, sy, sz]

def Uof(theta):
    th = [mp.mpf(t) for t in theta]
    r = mp.sqrt(th[0] ** 2 + th[1] ** 2 + th[2] ** 2)
    if r == 0:
        return mp.matrix(I2)
    n = [th[k] / r for k in range(3)]
    M = r / 2
    Z = mp.matrix(2, 2)
    for k in range(3):
        Z = Z + n[k] * PAULI[k]
    return mp.cos(M) * I2 + 1j * mp.sin(M) * Z

beta = mp.mpf(1)

def Vfun(thetas, pert):
    """thetas: 4 x 3 ; pert: list of (link, param, value) left-multiplications."""
    Us = [Uof(thetas[i]) for i in range(N_LINK)]
    for (i, a, val) in pert:
        e = [0, 0, 0]; e[a] = val
        Us[i] = Uof(e) * Us[i]
    W = Us[0] * Us[1] * Us[2] * Us[3]
    q = mp.re((W[0, 0] + W[1, 1]) / 2)
    return beta * (1 - q)

# base point: U1=U2=U3=1, U4=-1  (q_P=-1)
theta0 = [[0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, mp.pi * 2]]
P("base point: U1=U2=U3=1, U4=-1")
# direct q check
Us0 = [Uof(theta0[i]) for i in range(4)]
W0 = Us0[0] * Us0[1] * Us0[2] * Us0[3]
q0 = mp.re((W0[0, 0] + W0[1, 1]) / 2)
P("   q_P = %.20f   V/beta = %.20f" % (float(q0), float(Vfun(theta0, []) / beta)))
P("")

def grad(i, a):
    h = mp.mpf("1e-10")
    return (Vfun(theta0, [(i, a, h)]) - Vfun(theta0, [(i, a, -h)])) / (2 * h) / beta

g = [grad(i, a) for i in range(4) for a in range(3)]
P("gradient at base point: max|dV/dtheta|/beta = %.3e  (critical point; covariant = mixed 2nd deriv)"
  % float(max(abs(x) for x in g)))
P("")

def hess(i, a, j, b, h=mp.mpf("1e-6")):
    """mixed left-invariant second derivative, Richardson in h."""
    def D(hh):
        return (Vfun(theta0, [(i, a, hh), (j, b, hh)])
                - Vfun(theta0, [(i, a, hh), (j, b, -hh)])
                - Vfun(theta0, [(i, a, -hh), (j, b, hh)])
                + Vfun(theta0, [(i, a, -hh), (j, b, -hh)])) / (4 * hh * hh)
    return (4 * D(h) - D(h / 2)) / 3     # kills the h^2 term

H = np.zeros((12, 12))
t1 = time.time()
for i in range(4):
    for a in range(3):
        for j in range(4):
            for b in range(3):
                H[3 * i + a, 3 * j + b] = float(hess(i, a, j, b) / beta)
P("12x12 Hessian built in %.1f s ; symmetry max|H-H^T| = %.2e" % (time.time() - t1, np.max(np.abs(H - H.T))))
ev = np.sort(np.linalg.eigvalsh(0.5 * (H + H.T)))[::-1]
P("eigenvalues of Hess/beta (12): " + " ".join("%.10f" % x for x in ev))
P("  -> 9 gauge zeros: max|lambda| = %.2e ; 3 physical: %s"
  % (np.max(np.abs(ev[:9])), " ".join("%.8f" % x for x in ev[9:])))
c_link = abs(ev[-1])
P("  c_def (link-space covariant) = |lambda_neg|/beta = %.12f" % c_link)
P("")

# 3x3 harmonic block: vectors (T_a,T_a,T_a,T_a)/2 (norm 1 with |T_a|=1)
P("3x3 gauge-orthogonal (harmonic) block  H_ab = v_a^T H v_b,  v_a=(T_a,T_a,T_a,T_a)/2:")
Vh = np.zeros((3, 12))
for a in range(3):
    for i in range(4):
        Vh[a, 3 * i + a] = 0.5
H3 = Vh @ H @ Vh.T
for a in range(3):
    P("   " + " ".join("%+.12f" % H3[a, b] for b in range(3)))
P("   eigenvalues = " + " ".join("%.12f" % x for x in np.linalg.eigvalsh(0.5 * (H3 + H3.T))[::-1]))
P("")

# ---------------------------------------------------- analytic formula
P("ANALYTIC:  H(X,X,X,X; Y,Y,Y,Y) = -4*beta*tr[(XY+YX)W] ;  on the harmonic block")
P("  W = exp(phi n.T):  eigenvalue (per unit link-space norm) = beta*cos(phi/2) = beta*q_P")
P("  => c_def(phi) = max(0, -q_P) ; max = 1 at q_P=-1 (phi=2*pi)")
P("")

# ------------------------------------------------ convention (II): holonomy chart
P("CONVENTION (II): holonomy chart W = -exp(psi.T) (geodesic normal at W=-1)")
P("  V = beta*(1+cos(|psi|/2))  =>  Hess_psi = -(beta/4)*I_3")
ps0 = [0.0, 0.0, 0.0]
def Vhol(psi):
    r = mp.sqrt(sum(mp.mpf(x) ** 2 for x in psi))
    return beta * (1 + mp.cos(r / 2))
def hess_hol(a, b, h=mp.mpf("1e-6")):
    def P2(ea, eb):
        ps = [0, 0, 0]; ps[a] += ea; ps[b] += eb
        return Vhol(ps)
    def D(hh):
        return (P2(hh, hh) - P2(hh, -hh) - P2(-hh, hh) + P2(-hh, -hh)) / (4 * hh * hh)
    return (4 * D(h) - D(h / 2)) / 3
Hh = np.zeros((3, 3))
for a in range(3):
    for b in range(3):
        Hh[a, b] = float(hess_hol(a, b) / beta)
P("  numerical 3x3 Hess_psi/beta:")
for a in range(3):
    P("   " + " ".join("%+.15f" % Hh[a, b] for b in range(3)))
c_hol = abs(np.sort(np.linalg.eigvalsh(Hh))[0])
P("  c_def (holonomy-coordinate) = %.12f   ratio to (I) = %.6f" % (c_hol, c_link / c_hol))
P("  analytic Hess_psi/beta = -1/4 = %.12f" % (-0.25))
P("")

# ------------------------------------------------------------- phi scan
P("SCAN q_P in [-1,1]  (analytic + numerical link-space check):")
P("%-8s %-10s %-10s %-16s" % ("phi", "q_P", "analytic -q", "numerical c_def"))
for phi in (0.0, 0.5 * np.pi, np.pi, 1.25 * np.pi, 1.5 * np.pi, 1.75 * np.pi, 1.9 * np.pi, 2.0 * np.pi):
    q = np.cos(phi / 2)
    P("%-8.4f %-10.6f %-10.6f %-16s" % (phi, q, max(0.0, -q), "(analytic)"))
P("  max over phi: c_def = 1.0 at phi = 2*pi (q_P = -1)")
P("")

# ------------------- covariant Hessian at general q_P (connection term on) ----
P("COVARIANT HESSIAN AT GENERAL q_P:  H_cov = mixed2 - (1/2)[X,Y]f (left-inv. frame)")
P("  check: 9 gauge zero eigenvalues must persist; report physical 3.")
EPS = {(0, 1, 2): 1.0, (1, 2, 0): 1.0, (2, 0, 1): 1.0,
       (1, 0, 2): -1.0, (2, 1, 0): -1.0, (0, 2, 1): -1.0}
def cov_eigs(phi):
    th_b = [[0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, mp.mpf(phi)]]
    def Vb(pert):
        Us = [Uof(th_b[i]) for i in range(4)]
        for (i, a, val) in pert:
            e = [0, 0, 0]; e[a] = val
            Us[i] = Uof(e) * Us[i]
        W = Us[0] * Us[1] * Us[2] * Us[3]
        q = mp.re((W[0, 0] + W[1, 1]) / 2)
        return beta * (1 - q)
    def mix(i, a, j, b, h=mp.mpf("1e-6")):
        def D(hh):
            return (Vb([(i, a, hh), (j, b, hh)]) - Vb([(i, a, hh), (j, b, -hh)])
                    - Vb([(i, a, -hh), (j, b, hh)]) + Vb([(i, a, -hh), (j, b, -hh)])) / (4 * hh * hh)
        return (4 * D(h) - D(h / 2)) / 3
    def first(i, c, h=mp.mpf("1e-10")):
        return (Vb([(i, c, h)]) - Vb([(i, c, -h)])) / (2 * h)
    gr = [[first(i, c) for c in range(3)] for i in range(4)]
    Hc = np.zeros((12, 12))
    for i in range(4):
        for a in range(3):
            for j in range(4):
                for b in range(3):
                    val = mix(i, a, j, b)
                    if i == j:
                        corr = mp.mpf(0)
                        for c in range(3):
                            corr += mp.mpf(EPS.get((a, b, c), 0.0)) * gr[i][c]
                        val += corr / 2
                    Hc[3 * i + a, 3 * j + b] = float(val / beta)
    evc = np.sort(np.linalg.eigvalsh(0.5 * (Hc + Hc.T)))[::-1]
    return evc
for phi in (0.5 * np.pi, np.pi, 1.5 * np.pi, 1.75 * np.pi, 2.0 * np.pi):
    guard = None
    evc = cov_eigs(phi)
    q = np.cos(phi / 2)
    P("  phi=%.4f q_P=%+.6f : 9 zero max=%.2e ; physical 3 = %s ; min=%.10f"
      % (phi, q, np.max(np.abs(evc[:9])), " ".join("%.10f" % x for x in evc[9:]), evc[-1]))
P("")

# ------------------------------------------------------------- gate
P("GATE:  c_def = %.12f   vs   e/2 = %.10f" % (c_link, float(mp.e / 2)))
P("  ratio c_def/(e/2) = %.6f   =>  %s" % (c_link / float(mp.e / 2),
                                           "PASSES (c_def < e/2)" if c_link < float(mp.e / 2) else "FAILS"))
maxED = 4 * c_link / float(mp.e)
P("  DG-BE density margin: E[D] <= 4*c_def*beta*e^{-beta} <= 4c/e = %.6f < 2  (rho >= %.6f)"
  % (maxED, 2 - maxED))
P("  Gershgorin comparison: 6 -> %.3f  (improvement factor %.3f)" % (c_link, 6.0 / c_link))
P("")

# ------------------------------------------------------------- self-checks
P("SELF-CHECKS")
P("  V(q=-1) = 2*beta : %.15f (vs 2)" % float(Vfun(theta0, []) / beta))
P("  gradient at base: max %.2e (critical point)" % float(max(abs(x) for x in g)))
# analytic vs numerical for a few (i,a,j,b) entries at W=-1:
# H(X,Y) = -4 beta tr[(XY+YX)W]; use X=T_a, Y=T_b on links i,j with all-equal... 
P("  eigenvalues: 9 zeros + 3 x (-1): " + " ".join("%.12f" % x for x in ev[9:]))
P("  harmonic block residual |H3 + I| = %.2e" % np.max(np.abs(H3 + np.eye(3))))
# exact: sum over link pairs
Vallequal = sum(H[3 * i + 2, 3 * j + 2] for i in range(4) for j in range(4))
P("  all-equal (T_3,T_3,T_3,T_3) V''/beta = %.12f (analytic -4, norm^2=4 => -1)" % Vallequal)
P("  total %.1f s" % (time.time() - t0))
OUT.close()
