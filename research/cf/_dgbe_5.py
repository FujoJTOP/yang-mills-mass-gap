# -*- coding: utf-8 -*-
"""(G1)-unif, part 2: BE constant needs the GLOBAL curvature infimum.

V = -beta*E,  E = (1/2)Re tr(U1U2U3U4) + sum_{i,k}(1/2)Re tr(U_i S_ik).
Hess V = -beta*Hess E  =>  lambda_min(Hess V) = -beta*lambda_max(Hess E).
BE: rho >= 2 + beta*lambda_min(Hess V) >= 2 - beta * sup_U lambda_max(Hess E).
So the certificate needs  C(boundary) := sup_{U in G^4} lambda_max(Hess E(U)).
Free block: C = 1 (at q=-1)  =>  rho_BE = 2 - beta (matches GAP-VAR-10).
"""
import numpy as np
import io, sys, time
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
OUT = open("research/cf/_dgbe_5.out", "w", encoding="utf-8")
def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.write(s + "\n"); OUT.flush(); print(s)
t0 = time.time()

sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
PAULI = [sx, sy, sz]; I2 = np.eye(2, dtype=complex)

def Umat(th):
    th = np.asarray(th, float); r = np.linalg.norm(th)
    if r < 1e-15: return I2.copy()
    n = th / r
    return np.cos(r / 2) * I2 + 1j * np.sin(r / 2) * sum(n[k] * PAULI[k] for k in range(3))

def Efun(th, S):
    Us = [Umat(th[3 * i:3 * i + 3]) for i in range(4)]
    e = 0.5 * np.real(np.trace(Us[0] @ Us[1] @ Us[2] @ Us[3]))
    for i in range(4):
        for k in range(5):
            e += 0.5 * np.real(np.trace(Us[i] @ S[i][k]))
    return e

def hessE(th, S, h=1e-5):
    n = 12; H = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            ei = np.zeros(n); ei[i] = h; ej = np.zeros(n); ej[j] = h
            v = (Efun(th + ei + ej, S) - Efun(th + ei - ej, S)
                 - Efun(th - ei + ej, S) + Efun(th - ei - ej, S)) / (4 * h * h)
            H[i, j] = H[j, i] = v
    return H

def rand_su2(rng):
    q = rng.normal(size=4); q /= np.linalg.norm(q)
    return q[0] * I2 + 1j * (q[1] * sx + q[2] * sy + q[3] * sz)

P("BLOCK GATE: block = 4 links of one plaquette; 5 external staples per link")
P("  C(boundary) = sup_U lambda_max(Hess E) ; rho_BE = 2 - beta*C")
P("EST PEAK: 0.004 GB")
P("")

def boundary(kind, rng):
    S = [[None] * 5 for _ in range(4)]
    for i in range(4):
        for k in range(5):
            S[i][k] = (I2.copy() if kind == "vacuum" else
                       -I2.copy() if kind == "anti" else rand_su2(rng))
    return S

rng = np.random.default_rng(77)
signs = []
for mask in range(16):
    th = np.zeros(12)
    for i in range(4):
        th[3 * i + 2] = 0.0 if (mask >> i) & 1 == 0 else 2 * np.pi
    signs.append(th)

def supC(S, nrand=250):
    best = -1e9; arg = None
    for th in signs:
        v = float(np.linalg.eigvalsh(hessE(th, S))[-1])
        if v > best: best, arg = v, ("sign", th.copy())
    for _ in range(nrand):
        th = rng.normal(scale=2.0, size=12)
        v = float(np.linalg.eigvalsh(hessE(th, S))[-1])
        if v > best: best, arg = v, ("rand", th.copy())
    return best, arg

P("%-12s %-6s %-16s %-16s" % ("boundary", "rep", "C=sup lam_max", "rho_BE(beta=1)"))
rows = []
for kind in ("vacuum", "anti", "random"):
    for rep in range(3 if kind == "random" else 1):
        S = boundary(kind, rng)
        C, arg = supC(S)
        rows.append((kind, C))
        P("%-12s %-6d %-16.8f %-16.8f   (argmax %s)"
          % (kind, rep, C, 2 - 1.0 * C, arg[0]))
P("")
P("FREE-block self-check (M_i = 0): C must be 1 => rho_BE = 2-beta")
S0 = [[np.zeros((2, 2), dtype=complex) for _ in range(5)] for _ in range(4)]
C0, a0 = supC(S0, nrand=60)
P("   C(free) = %.8f   (expect 1)   argmax %s" % (C0, a0[0]))
P("")
P("SUMMARY over scanned boundaries (C = sup lambda_max):")
for kind in ("vacuum", "anti", "random"):
    cs = [r[1] for r in rows if r[0] == kind]
    P("   %-8s C in [%.4f, %.4f]  =>  rho_BE(beta) = 2 - beta*C in [%.4f, %.4f] at beta=1"
      % (kind, min(cs), max(cs), 2 - max(cs), 2 - min(cs)))
P("")
P("=> the strongest boundary gives C = %.4f, so rho_BE turns negative for beta > %.4f"
  % (max(r[1] for r in rows), 2.0 / max(r[1] for r in rows)))
P("TOTAL %.1f s" % (time.time() - t0))
OUT.close()
