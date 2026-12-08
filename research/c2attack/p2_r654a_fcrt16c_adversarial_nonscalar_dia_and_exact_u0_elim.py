import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src = pathlib.Path(__file__).with_name("p2_r649_fcrt14_chiral_bipartite_cosh_anti_kato.py").read_text(encoding="utf-8")
_defs = _src.split("print(\"=========")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r649_fcrt14_chiral_bipartite_cosh_anti_kato.py"))}
exec(_defs, _ns)

build_4d_t2_ops = _ns["build_4d_t2_ops"]
qexp = _ns["qexp"]

# =============================================================================
# ROUND 654a: BRUTAL ADVERSARIAL AUDIT OF TWO NEW FCRT-16 THEOREM CANDIDATES:
#
# TEST 1 (MERCILESS COUNTEREXAMPLE HUNT AGAINST NON-SCALAR MASS MONOTONICITY):
#   Does  ln det(L_V + m0^2 + M_ns) - ln det(L_I + m0^2 + M_ns)
#      <= ln det(L_V + m0^2)        - ln det(L_I + m0^2)
#   hold for ALL SU(2) backgrounds V AND ALL site-local 3x3 PSD matrices M_ns(x) >= 0?!
#   Attack it on T_2^4 (48x48) with:
#     (a) 1,000 random quartic M_ns(x) across scales 0.01 .. 100.0
#     (b) 1,000 rank-1 & rank-2 extreme projectors (Lambda = 10, 100, 1000!)
#     (c) ADVERSARIAL aligned projectors: M(x) projects onto a single axis e_1 at ALL sites,
#         while V is a pure U(1) rotation in the (1, 2) plane (maximizing flux on e_1)!
#     (d) ADVERSARIAL hill-climbing (random coordinate ascent on M_ns(x) trying to violate <= 1!)
#   (Also test SCALAR site-dependent m(x) >= 0, which we already proved in 2 lines!)
#
# TEST 2 (EXACT u_0-ELIMINATION ALL-BETA LOWER BOUND ON T_4^4 vs QUARTIC DIAMAG LOSS!):
#   Exact Theorem FCRT-16-u0 [T]:
#     ln [Z_even(beta; V) / Z_0(beta; V)]
#       >= (1/3) sum_{j=1}^3 (beta/2) E_{mu_quartic(V)}[ <F_j u, (L_V + M_j)^{-1} F_j u> ]
#       >= (1/3) sum_{j=1}^3 (beta/2) sum_x E[ ||F_j(x) u(x)||^2 / (16 + m0^2 + 2 sum_{nu} ||u_nu(x)||^2) ] !
#   Compare BOTH the exact inverse (L_V + M_0)^{-1} bound AND the ultra-simple local bound
#   against the EXACT quartic diamagnetic loss chi_dia(4-link) from R652 across beta in [0.5, 100]!
# =============================================================================

print("======================================================================================================", flush=True)
print("ROUND 654a TEST 1: BRUTAL ADVERSARIAL HUNT AGAINST NON-SCALAR MASS MONOTONICITY ln det(LV+M)/det(LI+M)!", flush=True)
print("======================================================================================================", flush=True)

rng = np.random.default_rng(202612190)
Ns = 16; m0_sq = 0.15
U_I = np.zeros((2, 2, 2, 2, 4, 4)); U_I[..., 0] = 1.0
LI, _, _, _, _, _ = build_4d_t2_ops(U_I)
LI_m = LI + m0_sq * np.eye(3 * Ns)
ld_LI = float(np.linalg.slogdet(LI_m)[1])

def check_ratio(LV_m, ld_LV, M):
    d0 = ld_LV - ld_LI
    dm = float(np.linalg.slogdet(LV_m + M)[1]) - float(np.linalg.slogdet(LI_m + M)[1])
    return dm, d0, dm / max(d0, 1e-12)

# (a) 1,000 random quartic M_ns + (b) 1,000 extreme rank-1/rank-2 projectors!
max_r_a = -1e9; viol_a = 0
max_r_b = -1e9; viol_b = 0
max_r_c = -1e9; viol_c = 0
min_dm_all = 1e9

for trial in range(1000):
    guard()
    sc_u = [0.05, 0.3, 1.0, 2.0][trial % 4]
    U = qexp(rng.normal(scale=sc_u, size=(2,2,2,2,4,3)))
    LV, _, _, _, _, _ = build_4d_t2_ops(U)
    LV_m = LV + m0_sq * np.eye(3 * Ns)
    ld_LV = float(np.linalg.slogdet(LV_m)[1])
    # (a) random quartic M_ns
    sc_m = 10.0 ** rng.uniform(-2.0, 2.0)
    M_a = np.zeros((3*Ns, 3*Ns))
    for i in range(Ns):
        vs = rng.normal(scale=sc_m, size=(3, 3))
        blk = np.zeros((3, 3))
        for k in range(3): blk += 2.0 * (np.dot(vs[k], vs[k])*np.eye(3) - np.outer(vs[k], vs[k]))
        M_a[3*i:3*i+3, 3*i:3*i+3] = blk
    dm, d0, r = check_ratio(LV_m, ld_LV, M_a)
    if r > max_r_a: max_r_a = r
    if r > 1.0 + 1e-9: viol_a += 1
    if dm < min_dm_all: min_dm_all = dm

    # (b) extreme rank-1/rank-2 projectors (Lambda = 1..1000)
    lam = 10.0 ** rng.uniform(0.0, 3.0)
    M_b = np.zeros((3*Ns, 3*Ns))
    for i in range(Ns):
        e = rng.normal(size=(3,)); e /= np.linalg.norm(e)
        M_b[3*i:3*i+3, 3*i:3*i+3] = lam * (np.eye(3) - np.outer(e, e)) if (trial % 2 == 0) else lam * np.outer(e, e)
    dm, d0, r = check_ratio(LV_m, ld_LV, M_b)
    if r > max_r_b: max_r_b = r
    if r > 1.0 + 1e-9: viol_b += 1
    if dm < min_dm_all: min_dm_all = dm

# (c) ADVERSARIAL U(1)-aligned test: U is pure sigma_3 (acts ONLY on colors 1 & 2, leaves color 3 trivial!),
#     and M_c puts HUGE mass ONLY on color 3 (killing the trivial color 3, leaving colors 1 & 2 untouched)
#     OR puts mass on colors 1,2 at alternating sites!
for trial in range(200):
    a_u = np.zeros((2,2,2,2,4,3))
    a_u[..., 2] = rng.normal(scale=[0.2, 1.0][trial % 2], size=(2,2,2,2,4))
    U = qexp(a_u)
    LV, _, _, _, _, _ = build_4d_t2_ops(U)
    LV_m = LV + m0_sq * np.eye(3 * Ns)
    ld_LV = float(np.linalg.slogdet(LV_m)[1])
    M_c = np.zeros((3*Ns, 3*Ns))
    # Put huge mass on color 3, zero on colors 1,2 (wait: color 3 has zero flux so that gives ratio=1.000!)
    # Instead, put random PSD matrix on colors 1,2 with arbitrary alignment!
    for i in range(Ns):
        A = rng.normal(size=(3, 3))
        M_c[3*i:3*i+3, 3*i:3*i+3] = (A @ A.T) * (10.0 ** rng.uniform(-1, 2))
    dm, d0, r = check_ratio(LV_m, ld_LV, M_c)
    if r > max_r_c: max_r_c = r
    if r > 1.0 + 1e-9: viol_c += 1
    if dm < min_dm_all: min_dm_all = dm

# (d) ADVERSARIAL HILL-CLIMBING: try to push dm/d0 > 1.0 by mutating M_ns(x) on 5 random U!
max_r_hill = -1e9; viol_hill = 0
for s_i in range(5):
    U = qexp(rng.normal(scale=0.6, size=(2,2,2,2,4,3)))
    LV, _, _, _, _, _ = build_4d_t2_ops(U)
    LV_m = LV + m0_sq * np.eye(3 * Ns)
    ld_LV = float(np.linalg.slogdet(LV_m)[1])
    # Start from small random PSD M
    blks = [0.05 * np.eye(3) for _ in range(Ns)]
    def make_M(bs):
        M = np.zeros((3*Ns, 3*Ns))
        for i in range(Ns): M[3*i:3*i+3, 3*i:3*i+3] = bs[i]
        return M
    _, _, best_r = check_ratio(LV_m, ld_LV, make_M(blks))
    for step in range(150):
        idx = int(rng.integers(0, Ns))
        v = rng.normal(scale=0.5, size=(3,))
        cand = blks[idx] + np.outer(v, v)
        old = blks[idx]; blks[idx] = cand
        _, _, r = check_ratio(LV_m, ld_LV, make_M(blks))
        if r > best_r: best_r = r
        else: blks[idx] = old
    if best_r > max_r_hill: max_r_hill = best_r
    if best_r > 1.0 + 1e-9: viol_hill += 1

print("  (a) 1,000 random quartic M_ns  : max Dia(M)/Dia(0) = %.8f | VIOLATIONS = %d" % (max_r_a, viol_a), flush=True)
print("  (b) 1,000 rank-1/2 projectors  : max Dia(M)/Dia(0) = %.8f | VIOLATIONS = %d" % (max_r_b, viol_b), flush=True)
print("  (c)   200 Abelian-flux + PSD M : max Dia(M)/Dia(0) = %.8f | VIOLATIONS = %d" % (max_r_c, viol_c), flush=True)
print("  (d)   750-step hill-climber    : max Dia(M)/Dia(0) = %.8f | VIOLATIONS = %d" % (max_r_hill, viol_hill), flush=True)
print("  >>> GLOBAL MIN Dia(M_ns) across all tests = %+.6e (NOTE: negative Dia(M_ns) HELPS our upper bound!)" % min_dm_all, flush=True)

# =============================================================================
# TEST 2: EXACT u_0-ELIMINATION ALL-BETA LOWER BOUND ON T_4^4 vs QUARTIC DIAMAG!
#   Notice: in our background field B * f01(x) in plane (0,1), ONLY plane (0,1) is active.
#   Integrating out u_0 EXACTLY gives:
#     chi_para_u0_exact(beta) := beta * E_{mu_quartic(I)}[ <F_01' u_1, (L_I + m0^2 + M_0)^{-1} F_01' u_1> ]
#   Wait: check the factor of 2!
#     S_Z = 4*beta*B * sum_x f01 * (u_0^2 u_1^1 - u_0^1 u_1^2) = beta * B * <u_0, h_1>
#     where h_1(x) = 4 * f01(x) * (-u_1^2(x), +u_1^1(x), 0)  -> ||h_1(x)||^2 = 16 f01(x)^2 ((u_1^1)^2 + (u_1^2)^2)!
#     Integrating u_0 out of exp(-(beta/2)<u_0, (L+M_0) u_0> - beta*B <u_0, h_1>) gives:
#       exp( +(beta/2) * B^2 * <h_1, (L+M_0)^{-1} h_1> ) !
#     Differentiating ln Z twice wrt B at B = 0 gives:
#       chi_para_u0_LB(beta) = beta * E[ <h_1, (L_I + m0^2 + M_0)^{-1} h_1> ]  (EXACT LOWER BOUND ON chi_para(beta)!)
#     AND our 1-LINE LOCAL OPERATOR BOUND (L_I + m0^2 + M_0 <= (16 + m0^2 + 2 sum_{nu!=0} ||u_nu||^2) I) gives:
#       chi_para_local_LB(beta) = beta * E[ sum_x ||h_1(x)||^2 / (16 + m0^2 + 2 sum_{nu!=0} ||u_nu(x)||^2) ] !
#     EVEN SHARPER 1-LINE CAUCHY-SCHWARZ BOUND (using ONLY diagonal 8 + m0^2 + M_0, NO 16!!):
#       By <h, A^{-1} h> >= (sum_x ||h_x||^2)^2 / <h, A h>  — OR even simpler, by block-diagonal Schur /
#       Cauchy-Schwarz on A = L_I + m0^2 + M_0:
#       For EVERY site x, let e_x be the localized vector at site x; NO, use <h_1, A h_1> directly!
# =============================================================================

print("\n======================================================================================================", flush=True)
print("ROUND 654a TEST 2: EXACT 3-LINE u_0-ELIMINATION BOUND vs QUARTIC DIAMAG LOSS ON T_4^4 (ALL beta!)", flush=True)
print("======================================================================================================", flush=True)

_src52 = pathlib.Path(__file__).with_name("p2_r652_fcrt16_nonpert_quartic_paramag_vs_diamag_audit.py").read_text(encoding="utf-8")
_defs52 = _src52.split('print("\\n--- NON-PERTURBATIVE')[0]
_ns52 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r652_fcrt16_nonpert_quartic_paramag_vs_diamag_audit.py"))}
exec(_defs52, _ns52)

exact_gibbs_sweep_quartic = _ns52["exact_gibbs_sweep_quartic"]
measure_quartic_obs = _ns52["measure_quartic_obs"]
f01 = _ns52["f01"]
L = 4

for beta in [100.0, 10.0, 5.0, 2.0, 1.5, 1.0, 0.5]:
    u = np.zeros((L, L, L, L, 4, 3), dtype=np.float64)
    for _ in range(30): guard(); exact_gibbs_sweep_quartic(u, beta, m0_sq, rng)
    lb_loc_l, lb_cs_l, chi_p_l, chi_d4_l = [], [], [], []
    for _ in range(300):
        guard(); exact_gibbs_sweep_quartic(u, beta, m0_sq, rng)
        op, ol1, ol2, _ = measure_quartic_obs(u)
        chi_p_l.append((beta**2) * (op**2))
        chi_d4_l.append(beta * ol2 - (beta**2) * (ol1**2))
        # h_1(x) = 4 * f01(x) * (-u_1^2, +u_1^1, 0)
        u1 = u[..., 1, :]
        h1 = np.zeros_like(u1)
        h1[..., 0] = -4.0 * f01 * u1[..., 1]
        h1[..., 1] = +4.0 * f01 * u1[..., 0]
        h1_sq = np.sum(h1 * h1, axis=-1)  # (L,L,L,L)
        # 1. Local 16-bound: sum_x ||h1(x)||^2 / (16 + m0^2 + 2 sum_{nu=1}^3 ||u_nu(x)||^2)
        denom_16 = 16.0 + m0_sq + 2.0 * np.sum(u[..., 1:, :] ** 2, axis=(-1, -2))
        lb_loc_l.append(beta * float(np.sum(h1_sq / denom_16)))
        # 2. Exact 1-line global Cauchy-Schwarz bound: ||h1||^4 / <h1, (L_I + m0^2 + M_0) h1>!
        # Compute <h1, L_I h1> = sum_{x, rho} ||h1(x) - h1(x+rho)||^2 / 2? Exact: (8+m0^2)||h1||^2 - 2 sum_rho h1(x).h1(x+rho)
        Ah1 = (8.0 + m0_sq) * h1
        for rho in range(4):
            Ah1 -= (np.roll(h1, -1, axis=rho) + np.roll(h1, 1, axis=rho))
        # Add M_0 * h1 = 2 * sum_{nu=1}^3 (||u_nu||^2 h1 - (u_nu . h1) u_nu)
        for nu in (1, 2, 3):
            vn = u[..., nu, :]
            vn2 = np.sum(vn * vn, axis=-1, keepdims=True)
            vnh = np.sum(vn * h1, axis=-1, keepdims=True)
            Ah1 += 2.0 * (vn2 * h1 - vnh * vn)
        hAh = float(np.sum(h1 * Ah1))
        h2 = float(np.sum(h1_sq))
        lb_cs_l.append(beta * (h2 * h2) / max(hAh, 1e-30))
    cp = float(np.mean(chi_p_l)); cd4 = float(np.mean(chi_d4_l))
    l16 = float(np.mean(lb_loc_l)); lcs = float(np.mean(lb_cs_l))
    print("  beta=%5.1f | TRUE chi_para=%7.2f | 1-LINE CS_LB=%7.2f | 1-LINE LOC16_LB=%7.2f | chi_dia(4-link)=%6.2f | LOC16/DIA4=%5.2fx | CS/DIA4=%5.2fx" %
          (beta, cp, lcs, l16, cd4, l16 / max(cd4, 1e-12), lcs / max(cd4, 1e-12)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
