# -*- coding: utf-8 -*-
"""DG-BE gate, part 2: covariant Hessian by geodesic 2nd derivatives.

Hess_ij = (1/2)[D2(e_i+e_j) - D2(e_i) - D2(e_j)],
D2(v)   = d^2/dt^2 V( U_i exp(t v_i) )_{t=0}      (geodesics of the product metric)
=> manifestly symmetric, no connection-term sign ambiguity.
Gauge invariance self-check: Hess . v_gauge = 0 for the 9 gauge directions.
"""
import numpy as np
import mpmath as mp
mp.mp.dps = 40
import io, sys, time
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
OUT = open("research/cf/_dgbe_2.out", "w", encoding="utf-8")
def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.write(s + "\n"); OUT.flush(); print(s)
t0 = time.time()

I2 = mp.matrix([[1, 0], [0, 1]])
PAULI = [mp.matrix([[0, 1], [1, 0]]), mp.matrix([[0, -1j], [1j, 0]]),
         mp.matrix([[1, 0], [0, -1]])]
T = [1j * PAULI[c] / 2 for c in range(3)]

def Uof(theta):
    th = [mp.mpf(x) for x in theta]
    r = mp.sqrt(sum(x * x for x in th))
    if r == 0:
        return mp.matrix(I2)
    Z = mp.matrix(2, 2)
    for k in range(3):
        Z += (th[k] / r) * PAULI[k]
    return mp.cos(r / 2) * I2 + 1j * mp.sin(r / 2) * Z

beta = mp.mpf(1)
P("BLOCK GATE: 4 links, 12 params, gauge orbit 9, physical 3, 1 plaquette, V=beta(1-q_P)")
P("EST PEAK: 0.0001 GB")
P("")

def cov_hess(phi):
    th_b = [[0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, mp.mpf(phi)]]
    Us0 = [Uof(th_b[i]) for i in range(4)]
    def Vg(v, t):
        Us = [Us0[i] * Uof([t * v[3 * i + a] for a in range(3)]) for i in range(4)]
        W = Us[0] * Us[1] * Us[2] * Us[3]
        return beta * (1 - mp.re((W[0, 0] + W[1, 1]) / 2))
    v0 = [mp.mpf(0)] * 12
    def D2(v, h=mp.mpf("1e-6")):
        def D(hh):
            return (Vg(v, hh) - 2 * Vg(v0, 0) + Vg(v, -hh)) / (hh * hh)
        return (4 * D(h) - D(h / 2)) / 3
    e = np.eye(12)
    d1 = [D2([mp.mpf(x) for x in e[i]]) for i in range(12)]
    H = np.zeros((12, 12))
    for i in range(12):
        H[i, i] = float(d1[i] / beta)
    for i in range(12):
        for j in range(i + 1, 12):
            v = [mp.mpf(e[i][k] + e[j][k]) for k in range(12)]
            val = 0.5 * (D2(v) - d1[i] - d1[j])
            H[i, j] = H[j, i] = float(val / beta)
    # gauge directions: U_i -> g_i U_i g_{i+1}^{-1}, X_i = delta U_i U_i^{-1}
    G = np.zeros((12, 12))
    eps = mp.mpf("1e-12")
    row = 0
    for j in range(4):
        for a in range(3):
            gs = [mp.matrix(I2) for _ in range(4)]
            ee = [0, 0, 0]; ee[a] = eps
            gs[j] = Uof(ee)
            for i in range(4):
                Ut = gs[i] * Us0[i] * gs[(i + 1) % 4].H
                X = Ut * Us0[i].H
                for c in range(3):
                    tr = (X * T[c])[0, 0] + (X * T[c])[1, 1]
                    G[row, 3 * i + c] = float(-2 * mp.re(tr) / eps)
            row += 1
    return H, G

P("%-9s %-11s %-11s %-24s %-11s %-10s" %
  ("phi", "q_P", "10x|H-H^T|", "physical 3 (ascending)", "max|Hg|/|g|", "c_def(phi)"))
for phi in (0.0, np.pi / 2, np.pi, 1.5 * np.pi, 1.75 * np.pi, 2.0 * np.pi):
    H, G = cov_hess(phi)
    ev = np.sort(np.linalg.eigvalsh(0.5 * (H + H.T)))
    z = max(np.linalg.norm(H @ g) / np.linalg.norm(g) for g in G)
    phys = ev[:3]
    P("%-9.4f %-11.6f %-11.2e %-24s %-11.2e %-10.8f"
      % (phi, np.cos(phi / 2), np.max(np.abs(H - H.T)),
         " ".join("%.8f" % x for x in phys), z, abs(phys[0])))
P("")
P("Note: c_def(phi) = |most negative eigenvalue| of the covariant Hessian.")
H2, G2 = cov_hess(2.0 * np.pi)
ev2 = np.sort(np.linalg.eigvalsh(0.5 * (H2 + H2.T)))
P("at q_P=-1: spectrum/beta = " + " ".join("%.8f" % x for x in ev2))
P("  (expect 9 zeros + 3 x (-1))")
P("TOTAL %.1f s" % (time.time() - t0))
OUT.close()
