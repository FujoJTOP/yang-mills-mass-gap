import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive
from scipy.sparse.linalg import LinearOperator, eigsh
from itertools import product

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 170.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 4096 * 64 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 14: (A) EXACT 4096-STATE Z_2 C_3 UNDER TRUE WORST-CASE DOMAIN-WALL FRUSTRATION")
print("                      (B) ANTI-FRUSTRATION TWO-ZONE (G_AF: th <= 2pi/3) QUANTITATIVE FEASIBILITY ON Q_1..Q_4")
print("=" * 114)

# ==============================================================================
# PART 14A: EXACT 4096-STATE Z_2 C_3 UNDER TRUE WORST-CASE FRUSTRATED EXTERNAL BOUNDARIES!
#   Test 6 distinct boundary field patterns at b = 0.24, 0.30, 0.36, 0.44:
#     1) h = 0 (free)
#     2) h = +4b everywhere (unfrustrated)
#     3) 1-face frustrated (flip 1 edge of face 0 -> 2 faces frustrated!)
#     4) 4-face frustrated (flip 2 opposite edges -> 4 faces frustrated!)
#     5) 6-face maximally frustrated (all 6 faces have product -1? Wait: prod of all 6 faces = +1 by Bianchi!
#        So max # of frustrated external face holonomies is 4 (or 6 if we use h = -4b on 3 edges -> 6 faces?
#        Check: each edge belongs to 2 faces, so sum of face parities mod 2 = 0 -> max frustrated faces = 6 if 3 disjoint edges flipped!
#        Wait: 3 edges forming a matching of the 6 faces -> ALL 6 FACES FRUSTRATED!!))
#     6) Half-strength h = 2b with all-6-faces frustrated (soft double well!)
# ==============================================================================
verts = list(product((0, 1), repeat=3))
edges = []; eidx = {}
for v in verts:
    for d in range(3):
        if v[d] == 0:
            eidx[(v, d)] = len(edges); edges.append((v, d))
faces = []
for fdim in range(3):
    for fval in (0, 1):
        d1, d2 = [d for d in range(3) if d != fdim]
        fl = []
        for s in (0, 1):
            v = [0, 0, 0]; v[fdim] = fval; v[d2] = s; fl.append(eidx[(tuple(v), d1)])
            v = [0, 0, 0]; v[fdim] = fval; v[d1] = s; fl.append(eidx[(tuple(v), d2)])
        faces.append(sorted(fl))

N_ST = 1 << 12
bits = ((np.arange(N_ST)[:, None] >> np.arange(12)[None, :]) & 1)
spins = 1.0 - 2.0 * bits
face_prods = np.ones((N_ST, 6), dtype=np.float64)
for fi, fl in enumerate(faces):
    for e in fl: face_prods[:, fi] *= spins[:, e]

# Find an edge subset whose flip frustrates ALL 6 faces (each face contains odd # of flipped edges)!
# Check: flip 3 edges that cover each of the 6 faces ONCE!
all6_signs = np.ones(12)
found_all6 = False
for e1 in range(12):
    for e2 in range(e1+1, 12):
        for e3 in range(e2+1, 12):
            s = np.ones(12); s[e1] = s[e2] = s[e3] = -1.0
            fps = [int(np.prod([s[e] for e in fl])) for fl in faces]
            if all(fp == -1 for fp in fps):
                all6_signs = s; found_all6 = True; break
        if found_all6: break
    if found_all6: break
assert found_all6, "Should find 3 edges frustrating all 6 faces!"

# Also find 1-edge flip (2 faces frustrated) and 2-edge flip (4 faces frustrated):
f2_signs = np.ones(12); f2_signs[0] = -1.0
f4_signs = np.ones(12); f4_signs[0] = -1.0; f4_signs[11] = -1.0

face_cosets_idx = []
for fl in faces:
    comp = [e for e in range(12) if e not in fl]
    cid = np.zeros(N_ST, dtype=np.int32)
    for bi, e in enumerate(comp):
        cid |= (((np.arange(N_ST) >> e) & 1) << bi)
    face_cosets_idx.append(cid)

def c3_z2_gaps(b, h_vec):
    logw = b * np.sum(face_prods, axis=1) + spins @ h_vec
    logw -= np.max(logw)
    w = np.exp(logw); w /= np.sum(w); sw = np.sqrt(w)
    def apply_H1(phi):
        out = 12.0 * phi
        for e in range(12):
            idx = np.arange(N_ST) ^ (1 << e)
            out -= (w * phi + sw * sw[idx] * phi[idx]) / (w + w[idx])
        return out
    w_sums = [np.bincount(cid, weights=w, minlength=256) for cid in face_cosets_idx]
    def apply_H1P(phi):
        out = 6.0 * phi
        for cid, ws in zip(face_cosets_idx, w_sums):
            num = np.bincount(cid, weights=sw * phi, minlength=256)
            out -= sw * (num[cid] / ws[cid])
        return out
    op1 = LinearOperator((N_ST, N_ST), matvec=lambda v: apply_H1(v) + 20.0 * float(np.dot(sw, v)) * sw, dtype=np.float64)
    opP = LinearOperator((N_ST, N_ST), matvec=lambda v: apply_H1P(v) + 20.0 * float(np.dot(sw, v)) * sw, dtype=np.float64)
    g1 = float(eigsh(op1, k=1, which='SA', tol=1e-7, maxiter=400, return_eigenvectors=False)[0])
    gP = float(eigsh(opP, k=1, which='SA', tol=1e-7, maxiter=400, return_eigenvectors=False)[0])
    return g1, gP

print("\n[PART 14A] EXACT 4096-STATE Z_2 C_3: TRUE WORST-CASE FRUSTRATION (ALL 6 FACES FRUSTRATED, h = 1b, 2b, 4b):")
print(f"  {'b':5s} | {'h=0 (1L/1P)':15s} | {'4b unfrust':15s} | {'4b 6-frust':15s} | {'2b 6-frust':15s} | {'1b 6-frust':15s}")
print("  " + "-" * 86)
for b in (0.18, 0.24, 0.30, 0.36, 0.44):
    guard(f"z2_{b}")
    r0 = c3_z2_gaps(b, np.zeros(12))
    ru = c3_z2_gaps(b, np.full(12, 4.0*b))
    r6_4 = c3_z2_gaps(b, 4.0*b * all6_signs)
    r6_2 = c3_z2_gaps(b, 2.0*b * all6_signs)
    r6_1 = c3_z2_gaps(b, 1.0*b * all6_signs)
    print(f"  {b:5.2f} | {r0[0]:.4f}/{r0[1]:.4f}   | {ru[0]:.4f}/{ru[1]:.4f}   | {r6_4[0]:.4f}/{r6_4[1]:.4f}   | {r6_2[0]:.4f}/{r6_2[1]:.4f}   | {r6_1[0]:.4f}/{r6_1[1]:.4f}")

# ==============================================================================
# PART 14B: QUANTITATIVE AUDIT OF ANTI-FRUSTRATION TWO-ZONE (G_AF) ON Q_1..Q_4!
#   Check the EXACT decoupled threshold tau_2Z^{dec}(m; rho_G, delta) for:
#     - delta_single(r=2, beta) from Probe 11B vs boundary size N_bdry(Q_m) = 24 (Q_1), 108 (Q_2)!
#     - Using L^1 threshold good event ("at most k frustrated faces on boundary")!
#     - Compare tau_2Z^{dec} against Free Maxwell and against SU(2) at beta in [0.65, 2.40]!
# ==============================================================================
print("\n[PART 14B] QUANTITATIVE AUDIT OF ANTI-FRUSTRATION TWO-ZONE (decoupled_good_zone_escape):")
# Recall: tau_2Z^{dec}(m; rho_G, delta) = tau_W(m) / (1 - sqrt(rho_G^2 + (1 - rho_G^2) * delta / (1 - delta)))
# Weighted Knabe thresholds tau_W(m):
#   m=1 (Q_1): 0.5000, m=2 (Q_2): 0.3333 (unw), m=3 (Q_3): 0.2129, m=4 (Q_4): 0.1559, m=5 (Q_5): 0.1197, m=8: 0.0647
tau_W_map = {1: 0.5000, 2: 0.3333, 3: 0.2129, 4: 0.1559, 5: 0.1197, 8: 0.0647}
print(f"  {'m':3s} | {'tau_W(m)':8s} | {'tau_2Z(rG=.2,d=.05)':19s} | {'tau_2Z(rG=.3,d=.10)':19s} | {'tau_2Z(rG=.5,d=.10)':19s} | {'FM 1-link(Q_m)':14s}")
print("  " + "-" * 96)
fm_1l = {1: 0.5000, 2: 0.1371, 3: 0.1125, 4: 0.080, 5: 0.058, 8: 0.025}
for m in (1, 2, 3, 4, 5, 8):
    tw = tau_W_map[m]
    vals = []
    for (rG, d) in [(0.20, 0.05), (0.30, 0.10), (0.50, 0.10)]:
        kap = math.sqrt(rG*rG + (1.0 - rG*rG) * (d / (1.0 - d)))
        vals.append(tw / (1.0 - kap))
    print(f"  {m:3d} | {tw:8.4f} | {vals[0]:19.4f} | {vals[1]:19.4f} | {vals[2]:19.4f} | {fm_1l[m]:14.4f}")

print(f"\nPROBE 14 DONE in {time.time()-t0:.2f}s")
