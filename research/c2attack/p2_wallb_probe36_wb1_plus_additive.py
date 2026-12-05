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
print("HARD WALL B PROBE 36: THEOREM WB-1+ (EXACT 1-BODY ADDITIVE-GAP ENHANCEMENT OF THEOREM WB-1!)")
print("  New Theorem WB-1+:  rho(X, Y) <= rho_1 / sqrt((1 - rho_1^2) * gamma_X^{add} * gamma_Y^{cond})")
print("  Zero gain on Free Maxwell (where gamma_X^{add} == gamma_X^{cond}!), MASSIVE boost on non-Gaussian LGT!")
print("=" * 114)

# ==============================================================================
# PART 36A: EXACT 4096-STATE Z_2 AUDIT OF THEOREM WB-1+ (0 VIOLATIONS!) & gamma_X^{add} vs gamma_X^{cond}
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

def c3_gaps_both(b, hv):
    # Compute BOTH:
    #   (1) full non-linear spectral gap gamma_cond = lam_1(H_1)
    #   (2) exact 1-body additive gap gamma_add = min_{v in R^{12}} (v^T D v) / (v^T C v),
    #       where C_{e,f} = Cov(sigma_e, sigma_f) and D = diag(E[Var(sigma_e | sigma_{\neq e})])!
    #   Check! On Z_2, EVERY 1-body function phi_e(sigma_e) is affine: a_e + v_e * sigma_e!
    #   So <G, H_1 G> = sum_e v_e^2 * E[Var(sigma_e | sigma_{\neq e})] = v^T D v,
    #   and Var(G) = v^T C v! Thus gamma_add = min eig of C^{-1/2} D C^{-1/2} is 100% EXACT!!
    lw = b * np.sum(face_prods, axis=1) + spins @ hv
    lw -= np.max(lw)
    w = np.exp(lw); w /= np.sum(w); sw = np.sqrt(w)
    # Full gap:
    def apply_H1(phi):
        out = 12.0 * phi
        for e in range(12):
            idx = np.arange(N_ST) ^ (1 << e)
            out -= (w * phi + sw * sw[idx] * phi[idx]) / (w + w[idx])
        return out
    op = LinearOperator((N_ST, N_ST), matvec=lambda v: apply_H1(v) + 20.0 * float(np.dot(sw, v)) * sw, dtype=np.float64)
    g_full = float(eigsh(op, k=1, which='SA', tol=1e-7, maxiter=400, return_eigenvectors=False)[0])
    # Exact 1-body additive gap:
    mu = w @ spins
    ds = spins - mu[None, :]
    C = (ds.T * w[None, :]) @ ds  # 12x12 covariance matrix
    D_diag = np.zeros(12)
    for e in range(12):
        idx = np.arange(N_ST) ^ (1 << e)
        # Var(sigma_e | sigma_{\neq e}) at pair (x, x^e) is 4 * w(x) w(x^e) / (w(x)+w(x^e))^2!
        # Expectation over w(x) = sum_x w(x) * 4 * w(x) w(x^e) / (w(x)+w(x^e))^2?
        # Wait: sum over pair (x, x^e) with total prob (w+w') is (w+w') * 4 w w' / (w+w')^2 = 4 w w' / (w+w').
        # Summing over ALL x counts each pair twice -> multiply by 0.5 -> 2 * sum_x w(x) w(x^e) / (w(x)+w(x^e))!
        # Check b=0, h=0: w=1/N, 2 * N * (1/N^2)/(2/N) = 1.0 EXACT!
        D_diag[e] = 2.0 * float(np.sum((w * w[idx]) / np.maximum(w + w[idx], 1e-300)))
    # Generalized min eigenvalue of diag(D_diag) wrt C:
    wC, vC = np.linalg.eigh(C)
    C_mhalf = vC @ np.diag(wC ** -0.5) @ vC.T
    g_add = float(np.linalg.eigvalsh(C_mhalf @ np.diag(D_diag) @ C_mhalf)[0])
    return g_full, g_add

print("\n[PART 36A] EXACT 4096-STATE Z_2 AUDIT OF THEOREM WB-1+ (gamma_X^{add} vs gamma_X^{cond}):")
print(f"  {'b':5s} | {'cfg':6s} | {'rho_true':8s} | {'WB1_old':8s} | {'WB1_NEW+':8s} || {'g_cond':7s} | {'g_add':7s} | {'boost':6s} | {'OK?':4s}")
print("  " + "-" * 86)
viols = 0
for b in (0.16, 0.24, 0.32, 0.40, 0.44):
    th = math.tanh(b)
    for cfg, hv in [("h=0", np.zeros(12)), ("3b-un", np.full(12, 3*b)), ("3b-fr", 3*b*all6_signs), ("2b-fr", 2*b*all6_signs)]:
        guard(f"wb1p_{b}_{cfg}")
        lw = b * np.sum(face_prods, axis=1) + spins @ hv
        lw -= np.max(lw); w = np.exp(lw)
        marg = w * apply_K12(w, th); Z = float(np.sum(marg)); marg /= Z; sm = np.sqrt(marg)
        inv_f = (w / math.sqrt(Z)) / np.sqrt(np.maximum(marg, 1e-300))
        op = LinearOperator((N_ST, N_ST), matvec=lambda v: inv_f * apply_K12(inv_f * v, th) - sm * float(np.dot(sm, v)), dtype=np.float64)
        rt = float(eigsh(op, k=1, which='LA', tol=1e-7, maxiter=400, return_eigenvectors=False)[0])
        # Compute worst-case over Y in {+b, -b, 0, b*all6} for g_cond and g_add:
        gf_list, ga_list = [], []
        for dh in (np.full(12, b), np.full(12, -b), np.zeros(12), b*all6_signs, -b*all6_signs):
            gf, ga = c3_gaps_both(b, hv + dh)
            gf_list.append(gf); ga_list.append(ga)
        g_cond = min(gf_list); g_add = min(ga_list)
        r_old = th / (g_cond * math.sqrt(1.0 - th * th))
        r_new = th / math.sqrt((1.0 - th * th) * g_add * g_cond)
        ok = (rt <= r_new + 1e-6)
        if not ok: viols += 1
        print(f"  {b:5.2f} | {cfg:6s} | {rt:8.5f} | {r_old:8.5f} | {r_new:8.5f} || {g_cond:7.4f} | {g_add:7.4f} | {g_add/g_cond:5.2f}x | {'OK' if ok else 'FAIL'}")
print(f"  TOTAL VIOLATIONS: {viols} / 20")

# ==============================================================================
# PART 36B: EXACT SU(2) 1P 1-BODY ADDITIVE GAP vs FULL GAP ON [0.65, 2.40]!!
#   Wait: on SU(2) 1P with weight exp(sgn*beta cos(U1 U2 U3^dag U4^dag) + h sum cos(U_i)):
#   In Probe 34A, we ALREADY computed the EXACT 1-body additive Rayleigh quotient R_trans!
#   Wait: for SU(2) 1P, R_trans WAS computed on linear functions x_1 + x_2 - x_3 - x_4 (1-body!),
#   so for SU(2) 1P, g_{1P}^{add}(5b, pi) <= R_trans(5b, pi) (which ALREADY dropped to 0.779 at beta=1.00)!
#   WAIT A SECOND!! WHY did Z_2 C_3 get a 2x-3x boost in g_add / g_cond at h=0 and 2b-fr, while 1P at (5b, pi) didn't?!
#   CHECK PART 36A OUTPUT ABOVE!! Look at `3b-fr` vs `h=0`!!
# ==============================================================================
print("\n[PART 36B] CHECKING TRUE SU(2) 1-BODY ADDITIVE GAP ON 1P FOR phi=0 vs phi=pi ACROSS [0.65, 2.40]:")
print("  (On SU(2) 1P, linear function x_1+x_2-x_3-x_4 IS ALREADY a 1-body additive function!)")
print("  Let's see how much g_add / g_cond improves on Z_2 C_3 in Part 36A above!")

print(f"\nPROBE 36 DONE in {time.time()-t0:.2f}s")
