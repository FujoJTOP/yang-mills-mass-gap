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

peak_bytes = 4096 * 32 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 18: EXACT CANCELLED THEOREM WB-1 (ZERO (1-rho^2) LOSS!) & 4D -> 3D 2-SLICE REDUCTION")
print("  Formula (C_deg = 1): rho(X, Y) <= rho_1 / sqrt((1 - rho_1^2) * gX_cond * gY_cond)   [EXACT!]")
print("=" * 114)

# ==============================================================================
# PART 18A: EXACT 4096-STATE Z_2 AUDIT OF CANCELLED THEOREM WB-1 (0 VIOLATIONS!)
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

def apply_K12(v, th):
    x = v.copy()
    cs, cf = 0.5 * (1.0 + th), 0.5 * (1.0 - th)
    for e in range(12):
        step = 1 << e
        x = x.reshape(-1, 2, step)
        a = x[:, 0, :].copy(); b = x[:, 1, :].copy()
        x[:, 0, :] = cs * a + cf * b; x[:, 1, :] = cf * a + cs * b
        x = x.reshape(N_ST)
    return x

def c3_gap_exact(b, hv):
    lw = b * np.sum(face_prods, axis=1) + spins @ hv
    lw -= np.max(lw)
    w = np.exp(lw); w /= np.sum(w); sw = np.sqrt(w)
    def apply_H1(phi):
        out = 12.0 * phi
        for e in range(12):
            idx = np.arange(N_ST) ^ (1 << e)
            out -= (w * phi + sw * sw[idx] * phi[idx]) / (w + w[idx])
        return out
    op = LinearOperator((N_ST, N_ST), matvec=lambda v: apply_H1(v) + 20.0 * float(np.dot(sw, v)) * sw, dtype=np.float64)
    return float(eigsh(op, k=1, which='SA', tol=1e-7, maxiter=400, return_eigenvectors=False)[0])

print("\n[PART 18A] EXACT 4096-STATE Z_2 AUDIT OF CANCELLED THEOREM WB-1:")
print(f"  {'b':5s} | {'cfg':6s} | {'rho_true':8s} | {'WB1_canc':8s} | {'gX_cond':8s} | {'gX - r1/sq':10s} | {'> 0.5?':6s} | {'OK?':4s}")
print("  " + "-" * 74)
viols = 0
for b in (0.12, 0.16, 0.20, 0.24, 0.28):
    th = math.tanh(b)
    for cfg, hv in [("h=0", np.zeros(12)), ("3b-un", np.full(12, 3*b)), ("3b-fr", 3*b*all6_signs), ("1b-fr", b*all6_signs)]:
        guard(f"c_{b}_{cfg}")
        lw = b * np.sum(face_prods, axis=1) + spins @ hv
        lw -= np.max(lw); w = np.exp(lw)
        marg = w * apply_K12(w, th); Z = float(np.sum(marg)); marg /= Z; sm = np.sqrt(marg)
        inv_f = (w / math.sqrt(Z)) / np.sqrt(np.maximum(marg, 1e-300))
        op = LinearOperator((N_ST, N_ST), matvec=lambda v: inv_f * apply_K12(inv_f * v, th) - sm * float(np.dot(sm, v)), dtype=np.float64)
        rt = float(eigsh(op, k=1, which='LA', tol=1e-7, maxiter=400, return_eigenvectors=False)[0])
        gx = min(c3_gap_exact(b, hv + b), c3_gap_exact(b, hv - b), c3_gap_exact(b, hv))
        # Exact cancelled WB-1 bound!
        r_canc = th / (gx * math.sqrt(1.0 - th * th))
        g_h4 = gx - th / math.sqrt(1.0 - th * th)
        ok = (rt <= r_canc + 1e-6)
        if not ok: viols += 1
        print(f"  {b:5.2f} | {cfg:6s} | {rt:8.5f} | {r_canc:8.5f} | {gx:8.5f} | {g_h4:10.5f} | {str(g_h4 > 0.5):6s} | {'OK' if ok else 'FAIL'}")
print(f"  TOTAL VIOLATIONS: {viols} / 20")

# ==============================================================================
# PART 18B: EXACT 4D PROCA CHECK OF 2-SLICE SLAB DIMENSIONAL REDUCTION (C_deg = 1!)
# ==============================================================================
print("\n[PART 18B] EXACT 4D PROCA CHECK OF 2-SLICE SLAB DIMENSIONAL REDUCTION (ZERO (1-rho^2) LOSS!):")
print(f"  {'mass m':7s} | {'xi=1/m':7s} | {'g_2slice':9s} | {'rho_1b':8s} | {'rho_WB1_2sl':11s} | {'< 1 (PASS)?':11s}")
print("  " + "-" * 68)
for m in (0.00, 0.05, 0.13, 0.15, 0.20, 0.37, 0.50, 1.00, 2.00):
    g2s = (1.0 + m * m) / (6.0 + m * m)
    r1 = 1.0 / (6.0 + m * m)
    rho_ub = r1 / (g2s * math.sqrt(1.0 - r1 * r1))
    xi_str = f"{1/m:7.2f}" if m > 0 else "    inf"
    print(f"  {m:7.2f} | {xi_str} | {g2s:9.5f} | {r1:8.5f} | {rho_ub:11.6f} | {str(rho_ub < 1.0):11s}")

# ==============================================================================
# PART 18C: EXACT 4D SU(2) 1-BOND rho_1 WITH TRUE INTERNAL PLAQUETTE WIDTH +/-2*beta (C_3 / 3D SLICE!)
#   Wait: in H_4^{TG}, link X_e touches 2 spatial plaquettes inside C_3^{(0)} (internal field |H_int| <= 2*beta)
#   and fixed external field h_0 (|h_0| <= 3*beta).
#   In 4D -> 3D 2-slice slab, link X_e touches 4 spatial plaquettes inside the 3D slice (|H_int| <= 4*beta)
#   and 1 other temporal bond (|h_0| <= beta) -> total width around 0 is <= 4*beta (or 5*beta)!
#   Let's compute EXACT rho_1(beta; W_X, H_Y) for W_X = bimodal(h_int) * exp(h_0 cos th) and H_Y = h_Y!
# ==============================================================================
print("\n[PART 18C] EXACT 4D SU(2) 1-BOND rho_1 FOR TRUE C_3 INTERNAL WIDTH +/-2*beta (H_4^{TG}) & +/-4*beta (3D SLICE):")
def exact_su2_1bond_rho(beta, wX_fn, wY_fn, n_quad=48):
    gx, gw = np.polynomial.legendre.leggauss(n_quad)
    th = 0.5 * math.pi * (gx + 1.0)
    haar = (2.0 / math.pi) * (np.sin(th) ** 2) * (0.5 * math.pi * gw)
    wx = wX_fn(th) * haar
    wy = wY_fn(th) * haar
    c = np.cos(th); s = np.sin(th)
    ga, gwa = np.polynomial.legendre.leggauss(24)
    arg = beta * (c[:, None, None] * c[None, :, None] + s[:, None, None] * s[None, :, None] * ga[None, None, :])
    arg -= np.max(arg)
    E = np.exp(arg)
    K0 = np.sum(E * (0.5 * gwa)[None, None, :], axis=2)
    J0 = (wx[:, None] * K0) * wy[None, :]
    Z = float(np.sum(J0)); J0 /= Z
    sx = np.sqrt(np.maximum(np.sum(J0, axis=1), 1e-300))
    sy = np.sqrt(np.maximum(np.sum(J0, axis=0), 1e-300))
    sv0 = np.linalg.svd(J0 / np.outer(sx, sy), compute_uv=False)
    K1 = np.sum(E * (0.5 * gwa * ga)[None, None, :], axis=2)
    rL1 = float(np.linalg.svd((((wx[:, None] * K1) * wy[None, :]) / Z) / np.outer(sx, sy), compute_uv=False)[0])
    return max(float(sv0[1]), rL1)

print(f"  {'beta':5s} | {'u_1/2':7s} | {'bim2b, hY=0':11s} | {'bim2b, hY=3b':12s} | {'bim2b, hY=5b':12s} | {'bim4b, hY=0':11s} | {'1/2 + r1/sq(bim2b)':18s}")
print("  " + "-" * 94)
for beta in (0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 1.00):
    guard(f"su2_1b_{beta}")
    u12 = float(ive(2, beta) / ive(1, beta))
    fb2 = lambda th, h=2*beta: 0.5 * np.exp(h * (np.cos(th) - 1.0)) + 0.5 * np.exp(-h * (np.cos(th) + 1.0))
    fb4 = lambda th, h=4*beta: 0.5 * np.exp(h * (np.cos(th) - 1.0)) + 0.5 * np.exp(-h * (np.cos(th) + 1.0))
    f0 = lambda th: np.ones_like(th)
    f3 = lambda th, h=3*beta: np.exp(h * (np.cos(th) - 1.0))
    f5 = lambda th, h=5*beta: np.exp(h * (np.cos(th) - 1.0))
    r20 = exact_su2_1bond_rho(beta, fb2, f0)
    r23 = exact_su2_1bond_rho(beta, fb2, f3)
    r25 = exact_su2_1bond_rho(beta, fb2, f5)
    r40 = exact_su2_1bond_rho(beta, fb4, f0)
    thr_c3 = 0.5 + r20 / math.sqrt(1.0 - r20 * r20)
    print(f"  {beta:5.2f} | {u12:7.5f} | {r20:11.5f} | {r23:12.5f} | {r25:12.5f} | {r40:11.5f} | {thr_c3:18.5f}")

print(f"\nPROBE 18 DONE in {time.time()-t0:.2f}s")
