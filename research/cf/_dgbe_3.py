# -*- coding: utf-8 -*-
"""DG-BE (G1) first sub-proposition: LSI constant rho_1(beta) of the single
defect block (4 links, conditioned on q_P < 0).

Block: G^4 with Haar^4, density e^{beta(1-q)}, q = (1/2)tr(U1U2U3U4) in [-1,1].
Gauge reduction: every configuration is gauge equivalent to (1,1,1,W);
the product-Haar pushes forward to Haar on SU(2), and q depends on W only
=> the measure factorises as (Haar on the gauge fibre) x (base measure on W)
   dnu(W) ∝ e^{beta(1-q)} dHaar(W), conditioned on q<0.
In the unit-S^3 metric (|X|=1/2 generators, Ric=2g, same metric as CF415):
   W = exp((pi-delta) n.T) with delta = dist(W,-1) in [0, pi/2),  q = -cos(delta),
   dHaar ∝ sin^2(delta) d(delta) dOmega_2.
Boundary q=0 is the equator of S^3: totally geodesic (II=0) => Neumann,
no boundary term in the Bakry-Emery curvature.

rho_1(beta) = LSI constant of dnu.
  (a) BE certificate:  rho_BE = Ric_min + beta*lambda_min(Hess(1-q)) = 2 - beta*c_def
      with c_def = 1 (computed in _dgbe_1/_dgbe_2) -> rho_BE = 2 - beta.
  (b) exact Poincare constant (spectral gap) of dnu, l-sector Sturm-Liouville.
"""
import numpy as np
import scipy.linalg as sla
import io, sys, time
import mpmath as mp
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
OUT = open("research/cf/_dgbe_3.out", "w", encoding="utf-8")
def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.write(s + "\n"); OUT.flush(); print(s)
t0 = time.time()

P("BLOCK GATE: single defect block = 4 links (12 params, gauge orbit 9, physical 3),")
P("  1 plaquette, conditional measure on q_P<0 ; no lattice => all constants L-independent")
P("EST PEAK: 0.09 GB  (stiffness+mass N=2400 dense: 2*2400^2*8 = 92 MB)")
P("")

def gap_l(beta, l, N=1200):
    """smallest eigenvalue of  -(p phi')' + l(l+1) e^{b(1+cos d)} phi = lam p phi,
       p = e^{b(1+cos d)} sin^2 d ,  cells in d in [0,pi/2], Neumann both ends."""
    edges = (np.pi / 2) * (np.arange(N + 1) / N) ** 2.0
    xg, wg = np.polynomial.legendre.leggauss(6)
    S = np.zeros((N, N)); M = np.zeros(N)
    for j in range(N):
        a, b = edges[j], edges[j + 1]
        h = b - a
        half = h / 2; mid = (a + b) / 2
        xs = mid + half * xg
        ws = half * wg
        pv = np.exp(-beta * np.cos(xs)) * np.sin(xs) ** 2
        ev = np.exp(-beta * np.cos(xs))
        M[j] = np.sum(ws * pv)
        S[j, j] += l * (l + 1) * np.sum(ws * ev)
        # interface conductance to the right
        if j + 1 < N:
            di = edges[j + 1]
            pi_ = np.exp(-beta * np.cos(di)) * np.sin(di) ** 2
            c = pi_ / h
            S[j, j] += c; S[j, j + 1] -= c
            S[j + 1, j + 1] += c; S[j + 1, j] -= c
        # left boundary of cell 0 is d=0 where p=0 -> no flux (natural)
    ev = sla.eigh(S, np.diag(M), eigvals_only=True, subset_by_index=[0, 3])
    # l=0 sector contains the constant eigenfunction (lambda=0); take the 2nd
    return float(ev[1]) if l == 0 else float(ev[0])

P("%-8s %-14s %-14s %-14s %-14s" % ("beta", "gap l=0", "gap l=1", "gap l=2", "min gap"))
P("  (BE certificate rho_BE = 2 - beta*c_def = 2 - beta)")
res = {}
for beta in (0.0, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0, 20.0):
    g = [gap_l(beta, l) for l in (0, 1, 2)]
    gmin = min(g)
    res[beta] = gmin
    P("%-8.2f %-14.8f %-14.8f %-14.8f %-14.8f" % (beta, g[0], g[1], g[2], gmin))
P("")
P("SELF-CHECK beta=0 (uniform hemisphere): gap must be exactly 3 (l=1, S^3 eigenvalue)")
P("   gap l=1 at beta=0 = %.10f" % gap_l(0.0, 1))
P("   analytic: phi=sin(delta) solves the l=1 equation with lambda=3")
P("")
P("GRID CONVERGENCE (beta=1, l=0): N=600/1200/2400")
vals = [gap_l(1.0, 0, N=N) for N in (600, 1200, 2400)]
P("   %.10f  %.10f  %.10f   (differences %.2e, %.2e)"
  % (vals[0], vals[1], vals[2], abs(vals[1] - vals[0]), abs(vals[2] - vals[1])))
P("")
P("BE certificate vs exact gap:")
P("%-8s %-16s %-16s %-10s" % ("beta", "rho_BE=2-beta", "exact gap", "BE valid?"))
for beta in (0.5, 1.0, 2.0, 3.0):
    P("%-8.2f %-16.8f %-16.8f %-10s" % (beta, 2 - beta, res[beta],
                                        "yes" if beta < 2 else "NO (<=0)"))
P("")
P("beta->infinity: rho_BE = 2-beta  (linear, zero at beta=2, slope -1)")
P("   exact gap grows: gap(10)=%.6f gap(20)=%.6f ; ratios gap/beta = %.4f / %.4f"
  % (res[10.0], res[20.0], res[10.0] / 10, res[20.0] / 20))
P("TOTAL %.1f s" % (time.time() - t0))
OUT.close()
