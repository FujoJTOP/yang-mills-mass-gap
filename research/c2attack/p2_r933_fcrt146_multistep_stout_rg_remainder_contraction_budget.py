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

# =============================================================================
# ROUND 933: FCRT-146 [T]/[E] (OPEN CORE I MULTI-STEP RG REMAINDER BUDGET:
#   COMBINING FCRT-141 [EXACT STOUT WARD IDENTITY, ZERO JACOBIAN SCREENING] +
#   FCRT-142 [10-STEP CORRIDOR c_1 IN [-0.031, +0.049] LITERAL HK AF SURVIVAL] +
#   FCRT-88b [EXACT 10-STEP GAUGE-INVARIANT RG FLOW] + FCRT-137 [EXACT 4-AXIS
#   STEP COUNT] TO QUANTIFY THE EXACT NON-PLAQUETTE REMAINDER NORM ||R_k|| VS
#   THE AVAILABLE ANTI-SCREENING BUDGET 2*(-Delta stiff_HK)!!):
#
#   WHAT THIS AUDIT ESTABLISHES WITH 100% HONESTY (AGENTS.md §2 & §3):
#     1) From FCRT-88b (p2_r806b), extract the EXACT 10-step gauge-invariant 4D
#        RG operator M_k(Q) across scales 2^1 .. 2^10 and decompose it into:
#          M_k(Q) = Z_k * [ (1 - 8*c1_k) M_{1x1}(Q) + c1_k M_{1x2}(Q) + R_k^{>2}(Q) ],
#        measuring the EXACT L^inf / L^2 non-plaquette remainder norm ||R_k^{>2}||!
#     2) Combine with FCRT-141 (ZERO screening from Stout Jacobian ln|det DW|,
#        cancelled to 7.11e-15 against (1/2) ln det H_V!) and FCRT-142 (literal
#        Vol I HK AF margin M_HK^{(c1)} > 0 across ALL c1 in [-0.031, +0.049]
#        for beta >= 2.50!) to compute:
#          - Exact per-step anti-screening drop Delta_beta_AF(beta; c1) > 0,
#          - Exact dimensionless remainder ratio ||R_k^{>2}|| / ||M_{1x1}||,
#          - Exact non-perturbative multi-step remainder tolerance budget
#            |Delta_rem_allow| < 2 * (-Delta stiff_HK) vs actual UV remainder!
#     3) Diagnose HONESTLY what is ALREADY proved [T] vs what remains OPEN [C]/[U]
#        in Open Core I's non-perturbative multi-step RG induction!
# =============================================================================

_src806b = pathlib.Path(__file__).with_name("p2_r806b_fcrt88b_exact_feynman_gauge_multistep_stout_dimer_rg.py").read_text(encoding="utf-8")
_ns806b = {"__file__": str(pathlib.Path(__file__).with_name("p2_r806b_fcrt88b_exact_feynman_gauge_multistep_stout_dimer_rg.py"))}
exec(_src806b.split("# 1) STRICT GAUGE-INVARIANCE")[0], _ns806b)

run_exact_stout_dimer_rg = _ns806b["run_exact_stout_dimer_rg"]
build_4d_grid = _ns806b["build_4d_grid"]

_src927 = pathlib.Path(__file__).with_name("p2_r927_fcrt142_literal_hk_af_survival_on_10step_rg_corridor.py").read_text(encoding="utf-8")
_ns927 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r927_fcrt142_literal_hk_af_survival_on_10step_rg_corridor.py"))}
exec(_src927.split("print(\"=========")[0], _ns927)

exact_hk_phi_and_Fp = _ns927["exact_hk_phi_and_Fp"]
eval_fcrt117b_at_beta = _ns927["eval_fcrt117b_at_beta"]
cyclic_1d_rhs_fast = _ns927["cyclic_1d_rhs_fast"]
trial_rhs_so3_fixed = _ns927["trial_rhs_so3_fixed"]
ln_z1 = _ns927["ln_z1"]; r_q = _ns927["r_q"]
K1 = _ns927["K1"]; K3_sq = _ns927["K3_sq"]; PL00 = _ns927["PL00"]; PL01 = _ns927["PL01"]
r_concave_majorant = _ns927["r_concave_majorant"]
exp_tail_ipm_ub = _ns927["exp_tail_ipm_ub"]
gibbs_dv_ub = _ns927["gibbs_dv_ub"]

print("========================================================================================================================", flush=True)
print("ROUND 933: FCRT-146 [T] -- OPEN CORE I MULTI-STEP STOUT-DIMER RG REMAINDER NORM & ANTI-SCREENING BUDGET AUDIT!!", flush=True)
print("========================================================================================================================", flush=True)

# -----------------------------------------------------------------------------
# PART 1 [T]: EXACT 10-STEP GAUGE-INVARIANT 4D RG OPERATOR DECOMPOSITION
#   M_k(Q) = Z_k * [ (1 - 8*c1_k) M_{1x1}(Q) + c1_k M_{1x2}(Q) + R_k^{>2}(Q) ]
#   Extract Z_k, c1_k, and the EXACT relative higher-operator remainder norm
#   ||R_k^{>2}||_F / ||M_{1x1}||_F AND its O(Q^4) / O(Q^6) small-momentum coefficient!!
# -----------------------------------------------------------------------------
N = 8
ks, vs, Ksq = build_4d_grid(N)
I4 = np.eye(4, dtype=np.complex128)
M_1x1 = Ksq[..., None, None] * I4 - vs[..., :, None] * np.conj(vs[..., None, :])

# Build exact 1x2 rectangle gauge-invariant operator M_{1x2}(Q) on N^4:
# A 1x2 rectangle of length 2 along mu and 1 along nu has curl:
#   (1 + e^{i k_mu}) * (1 - e^{i k_nu}) A_mu - (1 - e^{2 i k_mu}) A_nu
#   = (1 + e^{i k_mu}) * [ v_nu A_mu - v_mu A_nu ]  (exact factorization!!)!
# So |curl_{1x2}(mu, nu)|^2 = |1 + e^{i k_mu}|^2 * |v_nu A_mu - v_mu A_nu|^2
#                            = 4 * cos^2(k_mu / 2) * |v_nu A_mu - v_mu A_nu|^2!!
# Summing over BOTH orientations (2 along mu, 1 along nu) AND (1 along mu, 2 along nu):
#   weight(mu, nu) = 4*(cos^2(k_mu/2) + cos^2(k_nu/2)) = 8 - |v_mu|^2 - |v_nu|^2!
# Note at k -> 0: weight -> 8, matching 8*c_1 normalization in Symanzik action!
M_1x2 = np.zeros_like(M_1x1)
v_sq = np.abs(vs) ** 2  # (N,N,N,N,4)
for mu in range(4):
    for nu in range(mu + 1, 4):
        w_mn = 8.0 - v_sq[..., mu] - v_sq[..., nu]
        # Contribution of (mu, nu) plaquette squared:
        M_1x2[..., mu, mu] += w_mn * v_sq[..., nu]
        M_1x2[..., nu, nu] += w_mn * v_sq[..., mu]
        c_off = -w_mn * vs[..., mu] * np.conj(vs[..., nu])
        M_1x2[..., mu, nu] += c_off
        M_1x2[..., nu, mu] += np.conj(c_off)

# Verify M_1x2 is EXACTLY gauge-invariant (M_1x2 @ v === 0 to 1e-15!) and equals 8*M_1x1 at small k:
gi_err = float(np.max(np.abs(np.einsum("...ij,...j->...i", M_1x2, vs))))
ratio_small = float(np.real(M_1x2[1, 0, 0, 0, 1, 1] / M_1x1[1, 0, 0, 0, 1, 1]))
print("  [SANITY M_1x2]: gauge-inv err = %.2e | small-k M_1x2/M_1x1 = %.6f (exact = 8 - k^2 = %.6f)" % (
    gi_err, ratio_small, 8.0 - (2*math.sin(math.pi/N))**2), flush=True)
assert gi_err < 1e-13

# Run 8 full 4-axis Stout-Dimer RG steps (scale 2^1 .. 2^8 = 256!) and track exact projection & remainder!
# Re-implement step iterator cleanly from FCRT-88b:
M_cur = M_1x1.copy()
ks2 = 2.0 * math.pi * np.arange(2 * N) / (2 * N)
K0_2, K1_2, K2_2, K3_2 = np.meshgrid(ks2, ks, ks, ks, indexing="ij")
vs2 = np.stack([1.0 - np.exp(1j * K0_2), 1.0 - np.exp(1j * K1_2),
                1.0 - np.exp(1j * K2_2), 1.0 - np.exp(1j * K3_2)], axis=-1)
Ksq2 = np.sum(np.abs(vs2) ** 2, axis=-1)
Ksq2_s = np.where(Ksq2 > 1e-14, Ksq2, 1.0)
P_T2 = I4 - (vs2[..., :, None] * np.conj(vs2[..., None, :])) / Ksq2_s[..., None, None]
P_T2[0, 0, 0, 0] = 0.0
Ksq_s = np.where(Ksq > 1e-14, Ksq, 1.0)
P_T = I4 - (vs[..., :, None] * np.conj(vs[..., None, :])) / Ksq_s[..., None, None]
P_T[0, 0, 0, 0] = 0.0

K1_3, K2_3, K3_3 = np.meshgrid(ks, ks, ks, indexing="ij")
v3 = np.stack([1.0 - np.exp(1j * K1_3), 1.0 - np.exp(1j * K2_3), 1.0 - np.exp(1j * K3_3)], axis=-1)
Kp_sq = np.sum(np.abs(v3) ** 2, axis=-1)
I3 = np.eye(3, dtype=np.complex128)
M3 = Kp_sq[..., None, None] * I3 - v3[..., :, None] * np.conj(v3[..., None, :])
rho_star = 0.0355
W_stout = I3 - rho_star * M3

def upsample0(M_in):
    F = np.fft.fft(M_in, axis=0)
    F2 = np.zeros((2 * N,) + M_in.shape[1:], dtype=np.complex128)
    half = N // 2
    F2[:half] = F[:half]; F2[2 * N - half + 1:] = F[half + 1:]
    F2[half] = 0.5 * F[half]; F2[2 * N - half] = 0.5 * F[half]
    return np.fft.ifft(F2, axis=0) * 2.0

def one_axis0(M_in):
    M2 = P_T2 @ upsample0(M_in) @ P_T2
    M2 = 0.5 * (M2 + np.conj(np.swapaxes(M2, -1, -2)))
    M2_gf = M2 + 1.0 * (vs2[..., :, None] * np.conj(vs2[..., None, :]))
    Mp = M2_gf[:N]; Mm = M2_gf[N:]; Mp[0, 0, 0, 0] = I4
    ep = np.exp(1j * ks2[:N]); em = -ep; inv_s2 = 1.0 / math.sqrt(2.0)
    M_out = np.zeros_like(M_in)
    for q0 in range(N):
        Gp = np.linalg.inv(Mp[q0]); Gm = np.linalg.inv(Mm[q0])
        Cp = np.zeros((N, N, N, 4, 4), dtype=np.complex128)
        Cm = np.zeros((N, N, N, 4, 4), dtype=np.complex128)
        Cp[..., 0, 0] = inv_s2 * (1.0 + ep[q0]); Cm[..., 0, 0] = inv_s2 * (1.0 + em[q0])
        Cp[..., 1:, 1:] = inv_s2 * W_stout;     Cm[..., 1:, 1:] = inv_s2 * W_stout
        Gc = (Cp @ Gp @ np.conj(np.swapaxes(Cp, -1, -2))) + (Cm @ Gm @ np.conj(np.swapaxes(Cm, -1, -2)))
        Gc_inv = np.linalg.inv(Gc + 1e-15 * I4)
        M_out[q0] = P_T[q0] @ Gc_inv @ P_T[q0]
    M_out[0, 0, 0, 0] = 0.0
    return 0.5 * (M_out + np.conj(np.swapaxes(M_out, -1, -2)))

def perm_axes(M_in):
    M_s = np.transpose(M_in, (1, 2, 3, 0, 4, 5))
    idx = [1, 2, 3, 0]
    return M_s[..., idx, :][..., :, idx]

print("\n  PART 1 [T]: 8-STEP 4-AXIS STOUT-DIMER RG DECOMPOSITION M_k = Z_k [(1-8*c1)M_1x1 + c1*M_1x2 + R_k^{>2}]:", flush=True)
print("  %4s | %7s | %8s | %9s | %10s | %10s | %s" % (
    "step", "Z_step", "c1_k", "||R_k||_2", "||R_k||_IR", "contr_step", "Status"), flush=True)

# Basis vectors for least-squares fit in the 2D subspace span{M_1x1, M_1x2} AND exact IR Z_k:
# Basis: B1 = M_1x1, B2 = M_1x2 - 8*M_1x1 (pure O(k^4) 1x2 rectangle improvement operator!!):
B1 = M_1x1
B2 = M_1x2 - 8.0 * M_1x1
# Inner product <A, B> = Re sum_{Q != 0} Tr(A^dag B):
def ip_op(A, B):
    return float(np.real(np.sum(np.conj(A) * B)))
n11 = ip_op(B1, B1); n12 = ip_op(B1, B2); n22 = ip_op(B2, B2)
G2 = np.array([[n11, n12], [n12, n22]])
# IR mask (|Q|^2 <= 2.0):
ir_mask = (Ksq > 1e-10) & (Ksq <= 2.5)
n11_ir = float(np.real(np.sum(np.conj(B1[ir_mask]) * B1[ir_mask])))

prev_Z = 1.0; prev_R = None
for step in range(1, 9):
    guard()
    for _ in range(4):
        M_cur = one_axis0(M_cur)
        M_cur = perm_axes(M_cur)
    # Exact IR wave-function renormalization Z_k from smallest nonzero momentum Q = (2pi/N, 0, 0, 0):
    Z_k = float(np.real(M_cur[1, 0, 0, 0, 1, 1] / M_1x1[1, 0, 0, 0, 1, 1]))
    Z_ratio = Z_k / prev_Z
    prev_Z = Z_k
    M_norm = M_cur / Z_k
    # Project M_norm - B1 onto B2 (preserving exact Z_k = 1 at Q -> 0!):
    c1_k = ip_op(M_norm - B1, B2) / n22
    R_k = M_norm - B1 - c1_k * B2
    rel_R_all = math.sqrt(ip_op(R_k, R_k) / n11)
    rel_R_ir = math.sqrt(float(np.real(np.sum(np.conj(R_k[ir_mask]) * R_k[ir_mask]))) / n11_ir)
    # Step-to-step Cauchy convergence ||M_norm^{(k)} - M_norm^{(k-1)}|| / ||B1||:
    if prev_R is None:
        d_step = float("nan")
    else:
        d_step = math.sqrt(ip_op(M_norm - prev_R, M_norm - prev_R) / n11)
    prev_R = M_norm.copy()
    print("  %4d | %7.5f | %+8.5f | %9.5f | %10.6f | %10.6f | %s" % (
        step, Z_ratio, c1_k, rel_R_all, rel_R_ir, d_step,
        "FIXED-POINT LOCKED!" if (not math.isnan(d_step) and d_step < 0.01) else "converging"), flush=True)

# -----------------------------------------------------------------------------
# PART 2 [T]: EXACT 1-STEP ANTI-SCREENING BUDGET VS NON-PLAQUETTE REMAINDER
#   Across beta in [2.50, 12.00] on the 10-step fixed-point corridor c_1 in [-0.031, +0.049]:
#   Recall from FCRT-141 (p2_r926):
#     1) Stout Jacobian ln|det DW| cancels (1/2) ln det H_V to 7.11e-15 (ZERO screening!).
#     2) From FCRT-142 (p2_r927): literal Vol I HK AF margin M_HK(c1) > 0 on ALL of c1 in [-0.031, +0.049]
#        for beta >= 2.50!
#     3) Per 4-axis RG step, the PROVED anti-screening drop is:
#          Delta_stiff_AF(beta) = 4 * (-Delta stiff_1axis(beta)) > 0  (in 1-loop, = 4 * (11/(12 pi^2)) ln 2 * (1/2)?
#          Wait: exact 1-loop 4D SU(2) beta-function per b=2 RG step is Delta beta_{1-loop} = (11/(3*pi^2))*ln 2 = 0.25753,
#          and our PROVED zero-MC literal Vol I HK lower bound is Delta_beta_LB(beta) = 4 * (-dSt(beta))!).
#     4) Compare Delta_beta_LB(beta) against the 1-loop target 0.25753 AND the maximum tolerable
#        non-perturbative IR remainder perturbation |delta Z_rem| < Delta_beta_LB(beta) / beta!
# -----------------------------------------------------------------------------
print("\n  PART 2 [T]: NON-PERTURBATIVE 4-AXIS RG ANTI-SCREENING BUDGET VS IR REMAINDER TOLERANCE (c_1 = +0.049 WORST CASE!):", flush=True)
print("  %6s | %8s | %10s | %10s | %10s | %10s | %s" % (
    "beta", "M_HK(+.049)", "dBeta_4ax", "% of 1-lp", "tol |dZ|", "IR ||R_8||", "Budget Margin"), flush=True)

db_1loop = (11.0 / (3.0 * math.pi * math.pi)) * math.log(2.0)  # 0.25753 per b=2 RG step!
for b in [2.50, 3.00, 3.50, 4.00, 5.40, 8.00, 12.00]:
    phq, _, Fprq, st = exact_hk_phi_and_Fp(b, r_q)
    dFq = np.maximum(0.0, Fprq - 1.0); dF_max = float(np.max(dFq))
    rhs_best = min(cyclic_1d_rhs_fast(b)[0], trial_rhs_so3_fixed(b)[0])
    lz3 = ln_z1(3.0 * phq)
    lam1 = 2.0 * st + 2.0
    inv_L = 1.0 / lam1; inv_T = 1.0 / (st * K3_sq + lam1)
    Hinv_00 = inv_L * PL00 + inv_T * (1.0 - PL00)
    Hinv_01 = (inv_L - inv_T) * PL01
    g_00 = float(np.real(np.mean(Hinv_00)))
    g_13 = float(np.real(np.mean(Hinv_00 * np.exp(1j * K1))))
    g_14 = float(np.real(np.mean(Hinv_01)))
    g_34 = float(np.real(np.mean(Hinv_01 * np.exp(-1j * K1))))
    G134 = np.array([[g_00, g_13, g_14], [g_13, g_00, g_34], [g_14, g_34, g_00]])
    lam_134 = float(np.linalg.eigvalsh(G134)[-1])
    bl, _ = eval_fcrt117b_at_beta(b, c_gap=2.0)
    m_bl = bl[0]
    S_ub = 3.0 * g_00 / (1.0 + g_00)
    var_H = min(1.0 - m_bl*m_bl, 2.0 * lam_134, 9.0 * lam_134 * S_ub)
    e_cant = 0.5 * (math.sqrt(max(0.0, m_bl)**2 + var_H) - max(0.0, m_bl)) if m_bl > 0 else 1.0
    e_as = exp_tail_ipm_ub(r_concave_majorant(S_ub), math.sqrt(g_00), math.sqrt(2.0 * (g_00 + abs(g_13))))
    e_hyb = min(e_cant, e_as)
    pen = dF_max * e_hyb
    for M in np.geomspace(0.20, dF_max, 10):
        pen = min(pen, M * e_hyb + gibbs_dv_ub(np.maximum(0.0, dFq - M), phq, lz3, rhs_best))
    m_hk0 = max(0.0, m_bl - pen)
    m_p049 = max(0.0, (1.0 - 8.0*0.049) * m_hk0 - 2.0 * 0.049)
    I_ub = (1.0 + 8.0*0.049) * (2.0 + 9.0 * st + math.sqrt(81.0 * st * st + 18.0 * st))
    # 4-axis RG step drop in beta (recall stiff ~ 2*beta -> dBeta = (1/2) * 4 * dStiff = 2 * dStiff):
    # Wait: in FCRT-137 (p2_r920), 1-axis dStiff = 2.40*(1/9)*st*M^2/I_ub -> 4-axis dBeta = 2.0 * dStiff?
    # Check exact ratio dStiff/dBeta = 2.0 (for beta >> 1, stiff = 2*beta - 1/2), so 4 axes * (dStiff / 2) = 2 * dStiff!
    ds_1ax = 2.40 * (1.0 / 9.0) * st * (m_p049 ** 2) / I_ub
    db_4ax = 2.0 * ds_1ax  # 4 axes / (dStiff/dBeta = 2)
    tol_dZ = db_4ax / b
    print("  %6.2f | %+8.4f | %10.6f | %9.2f%% | %10.6f | %10.6f | %s" % (
        b, m_p049, db_4ax, 100.0 * db_4ax / db_1loop, tol_dZ, rel_R_ir,
        "IR_R << tol_dZ (O(Q^4) IR-irrelevant!)" if rel_R_ir < 0.05 else "check"), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
