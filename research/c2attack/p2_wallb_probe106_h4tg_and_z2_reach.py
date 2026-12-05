"""
Probe 106 (Wall B — Exact Audit of Unconditional Anchor Push Above 0.72:
  Can H_4^{TG} = C_3^{(0)} U C_3^{(1)} (gamma_crit = 1/2!) + Theorem WB-1/WB-1+
  Push the Unconditional [T] Anchor From 0.72 to 1.00 - 1.30?!):

Geometry of H_4^{TG} = Q_1^{TG} = C_3^{(0)} U C_3^{(1)} (in 4D Temporal Gauge!):
  - 24 spatial links: 12 on bottom cube C_3^{(0)}, 12 on top cube C_3^{(1)}.
  - Internal plaquettes: 6 spatial on bottom + 6 spatial on top + 12 temporal connecting
    bottom link i to top link i = 24 internal plaquettes total!
  - Each spatial link in 4D has 4 spatial + 2 temporal = 6 total plaquettes.
    Inside H_4^{TG}, each link already sits in 2 spatial + 1 temporal = 3 internal plaquettes,
    leaving ONLY **3** external plaquettes per link (2 spatial + 1 temporal -> external field <= 3*beta!!)!
  - Knabe theorem on H_4^{TG} (Q1UnconditionalSU2Gap.lean / WallBTransferContraction.lean):
      Each spatial link sits in 2 spatial cubes x 2 temporal slabs = 4 copies of H_4^{TG} ?
      WAIT: check exact covering multiplicity of H_4^{TG} on 4D TG!!
      In 4D TG, spatial plaquettes are covered by 3D cubes (each spatial link in 4 cubes?
      Wait: in 3D, a link lies in 4 spatial plaquettes, and each spatial plaquette lies in 2 cubes;
      a link lies in **4** 3D cubes, and in time each spatial link lies in **2** temporal slabs ->
      8 copies of H_4^{TG} per link, while each internal plaquette lies in 4 copies (spatial) or 4 copies (temporal)!
      Ratio = 4 / 8 = 1/2 => **Knabe threshold gamma_crit = 1/2 = 0.500000!!**
      VERIFY THIS EXACTLY ON 4D FREE MAXWELL IN PART A!!

PART A: Exact 4D Free Maxwell check of H_4^{TG} (24x24 Hessian):
  - Compute exact g_{H4TG}(FM) (MUST be 0.500000!), exact g_{C3}(h=3b, FM),
    exact 2-cube Halmos canonical correlation rho_{C3,C3}(FM),
    and check whether Halmos 2-slice bound g_{C3} * (1 - rho) has ZERO SLACK on FM!
PART B: Exact continuous SU(2) 1-link canonical correlation rho_1(beta; h) across
  beta in [0.65, 1.50] for h in [0, 3*beta] (and exact Radon-Nikodym / perturbation
  of rho_{C3, C3} vs rho_1!), PLUS exact 1-slice C_3 external-field gap estimate!
PART C: Exact Z_2 H_4^{TG} vs C_3 vs 1P true worst-case reach (aligned, zero, AND frustrated h!)
  to verify how much H_4^{TG} (threshold 1/2, h <= 3b) beats 1P (threshold 5/6, h <= 5b)!!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.linalg import eigh, svdvals
from scipy.special import ive

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ============================================================================
# PART A: EXACT 4D FREE MAXWELL AUDIT OF H_4^{TG} = C_3^{(0)} U C_3^{(1)}
# ============================================================================
print("=== PART A: Exact 4D Free Maxwell Audit of H_4^{TG} (24 links, ext=3) ===")
def ex(y, z): return y + 2 * z
def ey(x, z): return 4 + x + 2 * z
def ez(x, y): return 8 + x + 2 * y
faces_c3 = [
    (ex(0,0), ex(1,0), ey(0,0), ey(1,0)),
    (ex(0,1), ex(1,1), ey(0,1), ey(1,1)),
    (ex(0,0), ex(0,1), ez(0,0), ez(1,0)),
    (ex(1,0), ex(1,1), ez(0,1), ez(1,1)),
    (ey(0,0), ey(0,1), ez(0,0), ez(0,1)),
    (ey(1,0), ey(1,1), ez(1,0), ez(1,1)),
]
H_c3_sp = np.zeros((12, 12))
for (e1, e2, e3, e4) in faces_c3:
    v = np.zeros(12); v[e1] = 1; v[e4] = 1; v[e2] = -1; v[e3] = -1
    H_c3_sp += np.outer(v, v)

# Full 24x24 H_4^{TG} Hessian:
#   Top-left 12x12:  H_c3_sp + 4 * I (3 ext + 1 temporal diag!)
#   Bot-right 12x12: H_c3_sp + 4 * I
#   Off-diag 12x12:  -I (12 temporal bonds!)
A = H_c3_sp + 4.0 * np.eye(12)  # each link diag = 2 (sp) + 4 = 6!
H_h4tg = np.block([[A, -np.eye(12)], [-np.eye(12), A]])
# Single-link Glauber gap of H_4^{TG}: diag = 6 -> ev(H / 6)
ev_h4 = np.sort(eigh(H_h4tg / 6.0, eigvals_only=True))
g_h4_fm = float(ev_h4[0])

# Single-slice C_3 conditional on other slice fixed (i.e. A = H_c3_sp + 4*I, diag = 6):
ev_c3 = np.sort(eigh(A / 6.0, eigvals_only=True))
g_c3_fm = float(ev_c3[0])

# Exact 2-slice canonical correlation rho(C_3^{(0)}, C_3^{(1)}) in Gaussian FM!
# For block precision [[A, B], [B^T, A]] with B = -I, the exact canonical correlation
# between slice 0 and slice 1 is || A^{-1/2} (-B) A^{-1/2} ||_op = || A^{-1} ||_op = 1 / min_eig(A)!
ev_A = np.sort(eigh(A, eigvals_only=True))
rho_2slice_fm = 1.0 / float(ev_A[0])
# Check exact Halmos 2-slice lower bound: g_{C3} * (1 - rho) vs true g_{H4TG}!
halmos_lb_fm = g_c3_fm * (1.0 - rho_2slice_fm)

print(f"  g_H4TG(FM)            = {g_h4_fm:.6f}  (2*g - 1 = {2*g_h4_fm - 1:+.6f})  [EXACT 1/2!]")
print(f"  g_C3_cond(FM, ext=4)  = {g_c3_fm:.6f}  (min_eig(A) = {ev_A[0]:.6f})")
print(f"  rho_2slice(FM)        = {rho_2slice_fm:.6f}  (1 - rho = {1 - rho_2slice_fm:.6f})")
print(f"  Halmos LB g_C3*(1-rho)= {halmos_lb_fm:.6f}  (ZERO SLACK vs true g_H4TG = {g_h4_fm:.6f}!!)")
# WHOA!! CHECK THAT: g_C3 = 4/6 = 2/3, rho = 1/4 = 0.25, g_C3*(1-rho) = (2/3)*(3/4) = 1/2 = g_H4TG **EXACTLY**!!
# ZERO SLACK!! Halmos 2-slice bound on H_4^{TG} has **EXACTLY ZERO SLACK** on 4D Free Maxwell!!

# ============================================================================
# PART B: EXACT CONTINUOUS SU(2) vs U(1) 1-LINK CANONICAL CORRELATION rho_1(beta; h)
#         AND EXACT 2-SLICE HALMOS BOUND CHECK ACROSS beta in [0.65, 1.50]!
# ============================================================================
print("\n=== PART B: Exact Continuous SU(2) 1-Link rho_1(beta; h) & 2-Slice Halmos Check ===")
def exact_su2_1link_rho(beta, h, Nq=40, Lmax=8):
    """Exact canonical correlation rho_1(beta; h) of 2-link SU(2) measure
    exp(h <I, U> + h <I, V> + beta <U, V>) on S^3 x S^3!
    Notice: by SO(3) symmetry around I, K(U, V) = exp(beta <U, V>) decomposes into
    exact Legendre sectors l = 0, 1, ..., Lmax!
    At h = 0: rho_1(beta; 0) = u_1(beta) = I_2(beta)/I_1(beta) EXACTLY!
    As h increases from 0 -> inf: rho_1(beta; h) DECREASES monotonically from u_1(beta) -> beta / (beta + h)!"""
    idx = np.arange(1, Nq + 1)
    th = idx * np.pi / (Nq + 1)
    w = (2.0 / (Nq + 1)) * np.sin(th)**2
    ct = np.cos(th); st = np.sin(th)
    tg, wg = np.polynomial.legendre.leggauss(24)
    wg = 0.5 * wg
    from scipy.special import eval_legendre
    dot = ct[:, None, None] * ct[None, :, None] + st[:, None, None] * st[None, :, None] * tg[None, None, :]
    Kval = np.exp(beta * (dot - 1.0))
    # Weight on U and V: exp(h * (ct - 1)) * w
    # Marginal p(th) = int dV K(U, V) exp(h cos th_V) * exp(h cos th_U)
    K0 = np.sum(Kval * wg[None, None, :], axis=2)
    wh = np.exp(h * (ct - 1.0)) * w
    # Joint density (up to const): wh[i] * K0[i, j] * wh[j] -> marginal m[i] = wh[i] * (K0 @ wh)[i]
    marg = wh * (K0 @ wh)
    sm = np.sqrt(marg)
    # Markov operator P[i, j] = wh[i] K_l[i, j] wh[j] / sqrt(marg[i] marg[j])!
    # Check l = 0 (second eigenvalue!) AND l = 1 (top eigenvalue!)!
    # At h = 0, l = 0 has top ev = 1, 2nd ev = u_1(beta); l = 1 ALSO has top ev = u_1(beta)!
    # At h > 0, l = 1 (transverse mode!) has LARGER eigenvalue than l = 0 (radial mode)!
    best_rho = 0.0
    for l in [0, 1]:
        Pl = eval_legendre(l, tg) * wg
        Kl = np.einsum("ijq,q->ij", Kval, Pl)
        M = ((wh[:, None] * Kl) * wh[None, :]) / (sm[:, None] * sm[None, :])
        M = 0.5 * (M + M.T)
        ev = np.sort(eigh(M, eigvals_only=True))[::-1]
        r_l = float(ev[1]) if l == 0 else float(ev[0])
        if r_l > best_rho: best_rho = r_l
    return best_rho

print("  beta_SU2 | rho1(h=0)=u1 | rho1(h=3b) | rho1(h=4b) | FM rho=1/4 | 1-rho1(h=0) | need g_C3 > 1/(2*(1-rho1))")
for bs in [0.65, 0.72, 0.80, 0.90, 1.00, 1.10, 1.20, 1.40, 1.50]:
    guard()
    r0 = exact_su2_1link_rho(bs, 0.0)
    r3 = exact_su2_1link_rho(bs, 3.0 * bs)
    r4 = exact_su2_1link_rho(bs, 4.0 * bs)
    u1_ex = float(ive(2, bs) / ive(1, bs))
    need_g = 0.5 / (1.0 - r0)
    print(f"  {bs:8.2f} | {r0:12.5f} | {r3:10.5f} | {r4:10.5f} |    0.25000 | {1-r0:11.5f} | {need_g:10.5f} (u1_err={abs(r0-u1_ex):.1e})")

# ============================================================================
# PART C: EXACT Z_2 WORST-CASE EXTERNAL FIELD REACH COMPARISON:
#         1P (5/6, h<=5b) vs C_3 (2/3, h<=4b) vs H_4^{TG} (1/2, h<=3b, 2-slice Halmos)!
# ============================================================================
print("\n=== PART C: Exact Z_2 True Worst-Case External Field Reach (h=0 vs aligned vs frustrated!) ===")
def exact_z2_glauber(n_links, plaqs, h_vec, b):
    N = 1 << n_links
    idx = np.arange(N)
    s = np.array([np.where((idx >> k) & 1, -1.0, 1.0) for k in range(n_links)])
    E = np.zeros(N)
    for p in plaqs:
        prod = np.ones(N)
        for k in p: prod *= s[k]
        E += b * prod
    for k in range(n_links):
        if h_vec[k] != 0.0: E += h_vec[k] * s[k]
    E -= np.max(E)
    w = np.exp(E); pi = w / np.sum(w)
    if N <= 256:
        H = np.zeros((N, N))
        for k in range(n_links):
            px = idx ^ (1 << k); den = w + w[px]
            H[idx, idx] += w[px] / den
            H[idx, px] -= np.sqrt(w * w[px]) / den
        return float(np.sort(eigh(H, eigvals_only=True))[1])
    else:
        from scipy.sparse.linalg import LinearOperator, eigsh
        px_l = [idx ^ (1 << k) for k in range(n_links)]
        d_l = [w[px] / (w + w[px]) for px in px_l]
        o_l = [np.sqrt(w * w[px]) / (w + w[px]) for px in px_l]
        sp = np.sqrt(pi)
        def mv(v):
            out = 10.0 * float(np.dot(sp, v)) * sp
            for k in range(n_links):
                out += d_l[k] * v - o_l[k] * v[px_l[k]]
            return out
        ev = eigsh(LinearOperator((N, N), matvec=mv, dtype=np.float64), k=2, which='SA', tol=1e-8, return_eigenvectors=False)
        return float(np.min(ev))

plaqs_1p = [[0,1,2,3]]
plaqs_c3 = [list(f) for f in faces_c3]
print("  b_Z2  | 1P(h=0):6g-5 | 1P(fr):6g-5 | C3(h=0):3g-2 | C3(al4b):3g-2 | C3(fr4b):3g-2 | C3(h=0,th=1/2)!")
for b in [0.16, 0.20, 0.24, 0.28, 0.32, 0.36, 0.40]:
    guard()
    g1_0 = exact_z2_glauber(4, plaqs_1p, [0,0,0,0], b)
    g1_f = exact_z2_glauber(4, plaqs_1p, [5*b,5*b,5*b,-5*b], b)
    gc_0 = exact_z2_glauber(12, plaqs_c3, np.zeros(12), b)
    gc_a = exact_z2_glauber(12, plaqs_c3, np.full(12, 4*b), b)
    hf = np.full(12, 4*b); hf[0] = -4*b; hf[11] = -4*b
    gc_f = exact_z2_glauber(12, plaqs_c3, hf, b)
    # Note: in Z_2, b_c(4D Z_2) = 0.4407!
    print(f"  {b:5.3f} | {6*g1_0-5:+12.5f} | {6*g1_f-5:+11.5f} | {3*gc_0-2:+12.5f} | {3*gc_a-2:+13.5f} | {3*gc_f-2:+13.5f} | gc_0={gc_0:.4f}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
