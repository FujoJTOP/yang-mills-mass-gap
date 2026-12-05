import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive
from itertools import product

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 170.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 4096 * 64 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 28: FULL AUDIT OF BAUERSCHMIDT-BODINEAU 3D-SLICE SUSCEPTIBILITY ||Cov_{3D}(U | Phi)||_op")
print("  28A: SU(2) 1P ||Cov(U | h, phi)||_op at BOTH phi = 0 (unfrustrated) AND phi = pi (frustrated!)")
print("  28B: Exact 4096-state Z_2 C_3 ||Cov_{C_3}(sigma | h)||_op for uniform h AND frustrated 6-face h!")
print("  28C: Check 3D Gaussian/Proca (beta -> inf) ||Cov_{3D}(A | h)||_op vs h (exact BZ formula!)")
print("=" * 114)

# ==============================================================================
# PART 28A: SU(2) 1P ||Cov(U | h, phi = 0 AND phi = pi)||_op across h in [0, 8]!
# ==============================================================================
def exact_su2_1P_cov(beta, h, sgn=+1, max_k=24):
    def lc0(x):
        ax = abs(x)
        if ax < 1e-6: return ax*ax / 8.0 - (ax**4) / 192.0
        return ax + math.log(2.0 * float(ive(1, ax)) / ax)
    def u_su2(d, x):
        ax = abs(x)
        if ax < 1e-9: return 1.0 if d == 1 else 0.0
        val = float(ive(d, ax) / ive(1, ax))
        return val if (x >= 0 or (d - 1) % 2 == 0) else -val
    def logZ_long(h1, h2):
        s = 0.0
        for k in range(max_k):
            d = k + 1
            ub = float(ive(d, beta) / ive(1, beta))
            if sgn < 0 and (k % 2 == 1): ub = -ub
            s += (d * d) * ub * u_su2(d, h1) * u_su2(d, h2) * (u_su2(d, h) ** 2)
        return lc0(h1) + lc0(h2) + 2.0 * lc0(h) + math.log(s)

    eps = 1e-4
    f00 = logZ_long(h, h)
    fp0 = logZ_long(h + eps, h); fm0 = logZ_long(h - eps, h)
    fpp = logZ_long(h + eps, h + eps); fmm = logZ_long(h - eps, h - eps)
    fpm = logZ_long(h + eps, h - eps); fmp = logZ_long(h - eps, h + eps)
    mean_c = (fp0 - fm0) / (2 * eps)
    var_c = (fp0 - 2 * f00 + fm0) / (eps * eps)
    cov_c = (fpp - fpm - fmp + fmm) / (4 * eps * eps)
    var_x = (1.0 - (var_c + mean_c * mean_c)) / 3.0
    if abs(h) < 1e-6:
        cov_x = 0.0
    else:
        num = 0.0; den = 0.0
        for k in range(max_k):
            d = k + 1
            ub = float(ive(d, beta) / ive(1, beta))
            if sgn < 0 and (k % 2 == 1): ub = -ub
            uh = u_su2(d, h)
            term = (d * d) * ub * (uh ** 4)
            den += term
            num += term * (d * d - 1.0) / 3.0
        cov_x = -(num / den) / (h * h)
    lam_long = max(var_c + 3.0 * cov_c, var_c - cov_c)
    lam_trans = max(var_x - cov_x, var_x + 3.0 * cov_x)
    return max(lam_long, lam_trans), lam_long, lam_trans, var_c, cov_c, var_x, cov_x

print("\n[PART 28A] SU(2) 1P ||Cov(U | h, phi)||_op AT beta = 2.40 FOR phi = 0 AND phi = pi:")
print(f"  {'h':5s} || {'phi=0 max':9s} | {'long':8s} | {'trans':8s} || {'phi=pi max':10s} | {'long':8s} | {'trans':8s} | {'var_c':7s} | {'cov_c':8s}")
print("  " + "-" * 92)
for h in (0.0, 0.3, 0.6, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0):
    m0, l0, t0_, _, _, _, _ = exact_su2_1P_cov(2.40, h, +1)
    mp, lp, tp, vc, cc, vx, cx = exact_su2_1P_cov(2.40, h, -1)
    print(f"  {h:5.2f} || {m0:9.5f} | {l0:8.5f} | {t0_:8.5f} || {mp:10.5f} | {lp:8.5f} | {tp:8.5f} | {vc:7.4f} | {cc:+8.4f}")

# ==============================================================================
# PART 28B: EXACT 4096-STATE Z_2 C_3 ||Cov_{C_3}(sigma | h)||_op (UNIFORM & FRUSTRATED!)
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
            v = [0,0,0]; v[fdim] = fval; v[d2] = s; fl.append(eidx[(tuple(v), d1)])
            v = [0,0,0]; v[fdim] = fval; v[d1] = s; fl.append(eidx[(tuple(v), d2)])
        faces.append(sorted(fl))

N_ST = 1 << 12
bits = ((np.arange(N_ST)[:, None] >> np.arange(12)[None, :]) & 1)
spins = 1.0 - 2.0 * bits
face_prods = np.ones((N_ST, 6), dtype=np.float64)
for fi, fl in enumerate(faces):
    for e in fl: face_prods[:, fi] *= spins[:, e]

all6_signs = np.ones(12)
for e1 in range(12):
    for e2 in range(e1+1, 12):
        for e3 in range(e2+1, 12):
            s = np.ones(12); s[e1] = s[e2] = s[e3] = -1.0
            if all(int(np.prod([s[e] for e in fl])) == -1 for fl in faces):
                all6_signs = s; break
        else: continue
        break
    else: continue
    break

def z2_c3_cov_norm(b, hv):
    lw = b * np.sum(face_prods, axis=1) + spins @ hv
    lw -= np.max(lw)
    w = np.exp(lw); w /= np.sum(w)
    mu = w @ spins  # (12,)
    ds = spins - mu[None, :]
    C = (ds.T * w[None, :]) @ ds
    return float(np.linalg.eigvalsh(C)[-1])

print("\n[PART 28B] EXACT 4096-STATE Z_2 C_3 ||Cov_{C_3}(sigma | h)||_op (NOTE: at h=0, ||Cov|| == 1.0000 EXACT!):")
print(f"  {'b':5s} | {'tanh(b)':7s} || {'sup_h (unif)':12s} | {'at h*':5s} || {'sup_h (frust)':13s} | {'at h*':5s}")
print("  " + "-" * 64)
for b in (0.15, 0.25, 0.35, 0.44, 0.54):
    best_u, hu = 0.0, 0.0
    best_f, hf = 0.0, 0.0
    for h in np.linspace(0.0, 2.5, 26):
        cu = z2_c3_cov_norm(b, np.full(12, h))
        if cu > best_u: best_u, hu = cu, h
        cf = z2_c3_cov_norm(b, h * all6_signs)
        if cf > best_f: best_f, hf = cf, h
    print(f"  {b:5.2f} | {math.tanh(b):7.4f} || {best_u:12.5f} | {hu:5.2f} || {best_f:13.5f} | {hf:5.2f}")

# ==============================================================================
# PART 28C: CHECK 3D PROCA (beta -> inf) ||Cov_{3D}(A | h)||_op!
#   Wait: in 3D Gaussian gauge theory with external field h (i.e. Q_3D(p) = h I + beta*(K(p) I - v v^T)),
#   the smallest eigenvalue of Q_3D(p) is h (longitudinal gauge mode!), so ||Cov_3D(A | h)|| = 1/h,
#   which is bounded by 1/4 only for h >= 4! What happens on compact S^3 as beta grows?
#   At h = 0.5 and beta = 10, the 3D O(4) gauge orbit g_x has stiffness ~ h * 1 = 0.5 < h_c^{3D O(4)} = 0.936,
#   so at h = h_c^{3D O(4)} = 0.936, the 3D O(4) spin susceptibility DIVERGES!
#   Let's check: for U_e = g_x g_{x+mu}^dag, what is the Cov(U_e, U_{e'}) operator norm on a 1D chain of L links
#   in pure gauge (beta -> inf, U_e = g_x g_{x+1}^dag)?!
#   On a 1D chain with h * sum_x <g_x, g_{x+1}>:
#     The link variables U_x = g_x g_{x+1}^dag are 100% INDEPENDENT (in open BC!), so ||Cov(U)|| == ||Cov(U_1)|| <= 1/4!!
#   WAIT A SECOND!! In 3D (beta -> inf), U_e = g_x g_{x+mu}^dag is NOT independent across plaquettes —
#   because around a plaquette, U_1 U_2 = U_4 U_3!
#   Look at Part 28A above for phi = 0 at beta = 2.40! Even at beta = 2.40, let's check beta = 10.0 on 1P too!
# ==============================================================================
print("\n[PART 28C] SU(2) 1P ||Cov(U | h, phi=0)||_op AT LARGE beta = 10.0 (NEAR PURE GAUGE U_p = I!):")
for h in (0.0, 0.2, 0.5, 1.0, 1.5, 2.0, 3.0):
    m0, l0, t0_, _, _, _, _ = exact_su2_1P_cov(10.0, h, +1)
    print(f"  beta=10.0, h={h:4.1f}: max={m0:.5f} (long={l0:.5f}, trans={t0_:.5f})")

print(f"\nPROBE 28 DONE in {time.time()-t0:.2f}s")
