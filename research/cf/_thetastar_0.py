# -*- coding: utf-8 -*-
"""theta* trial-function feasibility -- PROBE (degeneracy diagnostic).

Model = the repo's C-2 testbed transfer matrix: 4D Z2 lattice gauge theory,
T = M_f K M_f acting on the 3D SPATIAL lattice (2 states per link).
Same construction as research/cf/_C2_spectrum.py (copied semantics, not edited).

Purpose of this probe: find out whether the top eigenvalue of T is exactly
degenerate (and if so, what symmetry produces it), because
    theta* = 1 - lambda_2(P)^2 = 0  if lambda_0 = lambda_1.
No physics conclusion is drawn here.
"""
import numpy as np, io, sys, time
from math import comb

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')

# ---------- dimensions (see CLAUDE.md 7.7) ----------
def build_geom(L):
    Lx, Ly, Lz = L
    n2 = Lx * Ly * Lz
    def sid(x, y, z): return (x * Ly + y) * Lz + z
    def lid(x, y, z, d): return d * n2 + sid(x % Lx, y % Ly, z % Lz)
    NL = 3 * n2
    plaq, tp = [], []
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for (a, b) in ((0, 1), (0, 2), (1, 2)):
                    e1 = [0, 0, 0]; e2 = [0, 0, 0]; e1[a] = 1; e2[b] = 1
                    plaq.append([lid(x, y, z, a),
                                 lid(x + e1[0], y + e1[1], z + e1[2], b),
                                 lid(x, y, z, b),
                                 lid(x + e2[0], y + e2[1], z + e2[2], a)])
                for d, dd in enumerate(((1, 0, 0), (0, 1, 0), (0, 0, 1))):
                    tp.append((sid(x, y, z),
                               sid((x + dd[0]) % Lx, (y + dd[1]) % Ly, (z + dd[2]) % Lz),
                               lid(x, y, z, d)))
    return NL, plaq, tp, n2

def wht(a):
    n = a.size; h = 1
    while h < n:
        v = a.reshape(-1, 2, h)
        t = v[:, 0, :] - v[:, 1, :]
        v[:, 0, :] += v[:, 1, :]
        v[:, 1, :] = t
        h *= 2
    return a

def build_T(L, beta):
    NL, plaq, tp, n2 = build_geom(L)
    N = 2 ** NL
    F = np.zeros(N, dtype=np.float64)
    for u0 in range(2 ** n2):
        u0d = [(u0 // (2 ** s)) % 2 for s in range(n2)]
        d = np.zeros(NL)
        for (s1, s2, ll) in tp:
            d[ll] += 1.0 if u0d[s1] == u0d[s2] else -1.0
        arr = np.ones(1)
        for ll in range(NL):
            nn = arr.size
            a = np.exp(beta * d[ll]); b = np.exp(-beta * d[ll])
            new = np.empty(2 * nn); new[:nn] = arr * a; new[nn:] = arr * b
            arr = new
        F += arr
    Fh = wht(F); del F
    idx = np.arange(N, dtype=np.int64)
    Mf = np.ones(N, dtype=np.float64)
    for pl in plaq:
        t = np.zeros(N, dtype=np.int64)
        for l in pl:
            t ^= ((idx >> l) & 1)
        qq = 1.0 - 2.0 * t.astype(np.float64); del t
        Mf *= np.exp(-beta / 2 * (1.0 - qq)); del qq
    T = np.empty((N, N), dtype=np.float64)
    for a in range(N):
        T[a, :] = Mf[a] * Fh[idx ^ a] * Mf
    return T, Mf, Fh, plaq, NL

for L in [(2, 1, 1), (2, 2, 1)]:
    NL, plaq, tp, n2 = build_geom(L)
    N = 2 ** NL
    print("=" * 70)
    print("[dimcheck] L=%s (d_space=3, d_spacetime=4)" % (tuple(L),))
    print("[dimcheck]   NL_space = d_s*L^d_s = 3*%d = %d" % (n2, NL))
    print("[dimcheck]   len(plaq) = C(3,2)*L^d_s = 3*%d = %d" % (n2, len(plaq)))
    print("[dimcheck]   len(tp)   = d_s*L^d_s = %d" % len(tp))
    print("[dimcheck]   spacetime links d*L^d = 4*%d = %d (NOT exponentiated)" % (n2, 4 * n2))
    assert len(plaq) == 3 * n2 and len(tp) == NL
    # dense budget for this probe
    peak_bytes = 4 * N * N * 8 + 8 * N * 8
    print("EST PEAK: %.2f GB  (dense T + eigh workspace)" % (peak_bytes / 1e9))
    assert peak_bytes < 3e9, "PEAK TOO LARGE"
    for beta in (1.0,):
        t0 = time.time()
        T, Mf, Fh, plaq_, NL_ = build_T(L, beta)
        Ts = 0.5 * (T + T.T)
        ev, V = np.linalg.eigh(Ts)
        order = np.argsort(ev)[::-1]
        ev = ev[order]; V = V[:, order]
        r = ev / ev[0]
        print("--- beta=%.2f  N=%d  build+eigh %.1fs ---" % (beta, N, time.time() - t0))
        print("   top ratios r_i =", " ".join("%.12f" % x for x in r[:8]))
        print("   1-r_i         =", " ".join("%.3e" % (1 - x) for x in r[:8]))
        q = int((r > 1 - 1e-9).sum())
        print("   #eig within 1e-9 of r0 = %d" % q)
        # global flip u -> -u  <=>  index a -> N-1-a
        flip = (N - 1) - np.arange(N)
        for i in range(min(q, 3)):
            v = V[:, i]
            p_same = float(np.dot(v, v[flip]))
            p_alt = float(np.dot(v, -v[flip]))
            print("   v[%d]: <v,Sv>=%+.6f  <v,-Sv>=%+.6f  (S=same => %s)"
                  % (i, p_same, p_alt, "EVEN" if abs(p_same) > abs(p_alt) else "ODD"))
        # is v1 = S applied to v0?
        if q >= 2:
            w = V[:, 1] - np.dot(V[:, 1], V[:, 0]) * V[:, 0]
            w = w / np.linalg.norm(w)
            wS = V[:, 0][flip]
            wS = wS - np.dot(wS, V[:, 0]) * V[:, 0]
            wS = wS / np.linalg.norm(wS)
            print("   |<v1, S v0>| = %.6f  (1 => degeneracy is the flip symmetry)" % abs(float(np.dot(w, wS))))
        del T, Ts, V, ev
    print()
print("PROBE DONE")
