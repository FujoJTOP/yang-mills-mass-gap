import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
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
print("HARD WALL B PROBE 15: EXACT 4096-STATE Z_2 H_4^{TG} = C_3^{(0)} U C_3^{(1)} CUBE-TO-CUBE TRANSFER MATRIX T_{C_3}!")
print("  (Exact maximal correlation rho(C_3^{(0)}, C_3^{(1)}) = lambda_1(T_{C_3}) / lambda_0(T_{C_3}) via fast Walsh-Hadamard!)")
print("=" * 114)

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

N_ST = 1 << 12  # 4096 states per C_3 cube
bits = ((np.arange(N_ST)[:, None] >> np.arange(12)[None, :]) & 1)
spins = 1.0 - 2.0 * bits
face_prods = np.ones((N_ST, 6), dtype=np.float64)
for fi, fl in enumerate(faces):
    for e in fl: face_prods[:, fi] *= spins[:, e]

# Fast 12-bit tensor product convolution K_b^{tensor 12} acting on R^{4096}:
#   For each bit e = 0..11, 1-link kernel is [[1, th], [th, 1]] (where th = tanh(b), normalized by cosh(b))!
#   Apply bit-by-bit in O(12 * 4096) = 49,152 flops!!
def apply_K12(v, th):
    # Exact 1-link Z_2 transfer kernel: (1/cosh(b)) * [[e^b, e^{-b}], [e^{-b}, e^b]] = [[1+th, 1-th], [1-th, 1+th]]
    # Eigenvalues: (1+th)+(1-th) = 2 (on +1) and (1+th)-(1-th) = 2*th (on -1) -> exact ratio = th = tanh(b)!
    x = v.copy()
    c_same = 0.5 * (1.0 + th)
    c_flip = 0.5 * (1.0 - th)
    for e in range(12):
        step = 1 << e
        x = x.reshape(-1, 2, step)
        a = x[:, 0, :].copy()
        b = x[:, 1, :].copy()
        x[:, 0, :] = c_same * a + c_flip * b
        x[:, 1, :] = c_flip * a + c_same * b
        x = x.reshape(N_ST)
    return x

# Find 3 edges frustrating all 6 faces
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

def exact_h4tg_rho_and_gap(b, h_vec):
    """
    Compute EXACT maximal correlation rho(C_3^{(0)}, C_3^{(1)}) for symmetric boundary h_vec on BOTH cubes:
      Joint density: p(s0, s1) propto w(s0) * w(s1) * prod_{e=1}^{12} exp(b * s0_e * s1_e)
      where log w(s) = b * sum_F p_F(s) + sum_e h_e s_e.
    Notice: The symmetric transfer operator T = sqrt(w) * K_b^{tensor 12} * sqrt(w) has
      top eigenvalue lam_0 (with eigenvector psi_0 > 0) and second eigenvalue lam_1!
    WAIT A SECOND!! Check!
      The marginal density of s0 in p(s0, s1) is marg(s0) = w(s0) * (K12 w)(s0) / Z.
      Wait: is rho(C_3^{(0)}, C_3^{(1)}) equal to lam_1(T) / lam_0(T)?!
      CHECK CAREFULLY!!
      NO!! Look at the normalization of M(s0, s1) = p(s0, s1) / sqrt(marg(s0) * marg(s1))!
      M = D^{-1/2} P D^{-1/2} where P = diag(w) K12 diag(w) and D = diag(w * (K12 w))!!
      Only when w is ALREADY the Perron-Frobenius eigenvector of T (i.e. infinite cylinder!) is D propto w!
      For a 2-slice system H_4^{TG}, D = diag(w * (K12 w)) is EXPLICITLY KNOWN IN ONE CALL TO apply_K12(w)!!
      OH!! HOW CLEAN IS THAT!!
      Let m = w * apply_K12(w, th); sm = sqrt(m) (normalized so ||sm|| = 1!).
      Then the EXACT Markov correlation operator is:
        M v = (w / sm) * apply_K12((w / sm) * v, th) !!
      Its top eigenvalue is EXACTLY 1.000000 (with eigenvector sm!), and its second eigenvalue is
      EXACTLY rho(C_3^{(0)}, C_3^{(1)})!!
    """
    th = math.tanh(b)
    logw = b * np.sum(face_prods, axis=1) + spins @ h_vec
    logw -= np.max(logw)
    w = np.exp(logw)
    Kw = apply_K12(w, th)
    marg = w * Kw
    Z = float(np.sum(marg))
    marg /= Z
    # Wait: normalize w by sqrt(Z) so M = (w/sqrt(Z) / sm) K12 (w/sqrt(Z) / sm) has top eig = 1!
    inv_f = (w / math.sqrt(Z)) / np.sqrt(np.maximum(marg, 1e-300))
    sm = np.sqrt(marg)

    def apply_M(v):
        return inv_f * apply_K12(inv_f * v, th)

    # Verify top eigenvalue == 1.0 on sm!
    chk = float(np.dot(sm, apply_M(sm)))
    assert abs(chk - 1.0) < 1e-10, f"M top eig check failed: {chk}"

    # Second largest singular value / eigenvalue of M (since K12 is positive definite, M >= 0!):
    # Deflate sm: M_def v = M v - sm * <sm, v>
    op = LinearOperator((N_ST, N_ST), matvec=lambda v: apply_M(v) - sm * float(np.dot(sm, v)), dtype=np.float64)
    rho = float(eigsh(op, k=1, which='LA', tol=1e-7, maxiter=400, return_eigenvectors=False)[0])

    # Also compute exact g_{C_3} at the 4b-equivalent external field (h_vec + b on each link = worst-case conditioned on s1!)
    # Wait: for H_4^{TG}, external field on each cube is h_vec (|h_vec| <= 3*b: 2 spatial + 1 outer temporal!),
    # and conditioning on the OTHER cube adds +/- b on each link (so total <= 4*b)!
    # Let's compute g_{C_3} at h_vec (the unconditioned cube) AND at h_vec + b (conditioned on aligned s1):
    def c3_gap(hv):
        lw = b * np.sum(face_prods, axis=1) + spins @ hv
        lw -= np.max(lw)
        ww = np.exp(lw); ww /= np.sum(ww); sw = np.sqrt(ww)
        def apply_H1(phi):
            out = 12.0 * phi
            for e in range(12):
                idx = np.arange(N_ST) ^ (1 << e)
                out -= (ww * phi + sw * sw[idx] * phi[idx]) / (ww + ww[idx])
            return out
        op1 = LinearOperator((N_ST, N_ST), matvec=lambda v: apply_H1(v) + 20.0 * float(np.dot(sw, v)) * sw, dtype=np.float64)
        return float(eigsh(op1, k=1, which='SA', tol=1e-7, maxiter=400, return_eigenvectors=False)[0])

    g_c3_4b = min(c3_gap(h_vec + b), c3_gap(h_vec - b))
    return rho, g_c3_4b, g_c3_4b * (1.0 - rho)

print(f"\n  {'b (eq SU2)':13s} | {'tanh(b)':7s} | {'rho(h=0)':8s} | {'rho(3b-un)':10s} | {'rho(3b-fr)':10s} | {'rho(1b-fr)':10s} || {'min g_H4TG':10s} | {'> 0.5?':6s}")
print("  " + "-" * 96)
for b in (0.16, 0.20, 0.24, 0.28, 0.32, 0.36, 0.40, 0.44):
    guard(f"h4tg_{b}")
    r0, g0, p0 = exact_h4tg_rho_and_gap(b, np.zeros(12))
    ru, gu, pu = exact_h4tg_rho_and_gap(b, np.full(12, 3.0 * b))
    rf, gf, pf = exact_h4tg_rho_and_gap(b, 3.0 * b * all6_signs)
    r1, g1, p1 = exact_h4tg_rho_and_gap(b, 1.0 * b * all6_signs)
    min_p = min(p0, pu, pf, p1)
    # Approximate SU(2) beta where u_{1/2}(beta) = tanh(b):
    th_b = math.tanh(b)
    print(f"  {b:4.2f} (~{4.2*b:4.2f})  | {th_b:7.4f} | {r0:8.5f} | {ru:10.5f} | {rf:10.5f} | {r1:10.5f} || {min_p:10.5f} | {str(min_p > 0.5):6s}")

print(f"\nPROBE 15 DONE in {time.time()-t0:.2f}s")
