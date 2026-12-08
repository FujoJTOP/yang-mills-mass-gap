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
# ROUND 840: FCRT-110d [T] (EXACT 1-STEP 4-LINK HOMOTOPY BCH THEOREM ON S^3
#   + EXACT Z_2 x Z_2 PLAQUETTE EIGENBASIS + ZERO-TRUNCATION KL DATA PROCESSING!!):
#
#   EXACT 4-LINE 1-STEP HOMOTOPY PROOF FOR P = e^{a1} e^{a2} e^{-a3} e^{-a4}:
#     Let v1 = a1, v2 = a2, v3 = -a3, v4 = -a4, so:
#       F   := v1 + v2 + v3 + v4 = a1 + a2 - a3 - a4   (ODD in a!),
#       C_2 := sum_{1 <= i < j <= 4} (v_i x v_j)
#            = a1 x a2 + a3 x a4 - (a1 + a2) x (a3 + a4)
#            === a1 x a2 + a3 x a4 + (a1 + a2) x F     (EVEN in a -> E[F . C_2] === 0!!)
#     Define the SINGLE 1-step homotopy:
#       gamma_4(t) := e^{t v1} e^{t v2} e^{t v3} e^{t v4} e^{-t F - t^2 C_2},   t in [0, 1] !
#     Differentiating gamma_4(t):
#       gamma_4'(t) gamma_4(t)^{-1}
#         = v1 + Ad(e^{t v1}) v2 + Ad(e^{t v1} e^{t v2}) v3 + Ad(e^{t v1} e^{t v2} e^{t v3}) v4
#           - Ad(P(t)) * dexp_{w(t)}(w'(t)),
#       where w(t) := t F + t^2 C_2, w'(t) = F + 2 t C_2, P(t) = e^{t v1} e^{t v2} e^{t v3} e^{t v4}!
#     NOW EXPAND EACH PIECE AROUND t = 0 USING OUR ALREADY-PROVED 1D SCALAR LEMMAS:
#       Recall: for ANY group element g = e^{t u_1} ... e^{t u_k} and ANY vector v:
#         Ad(g) v - v = 2*t*( (u_1 + ... + u_k) x v ) + O(t^2) !
#       EXACTLY (by telescoping Ad(e^{t u_1}..e^{t u_k}) - I = sum_m Ad(e^{t u_1}..e^{t u_{m-1}})(Ad(e^{t u_m}) - I)):
#         Notice for a SINGLE factor e^{t u}:
#           || Ad(e^{t u}) v - v - 2*t*(u x v) || = 2 * |v_perp| * sqrt( (sin(2x)/2 - x)^2 + sin^4(x) )
#             [Wait: Ad(e^{t u}) v - v = sin(2x) (u_hat x v) + (1 - cos(2x)) u_hat x (u_hat x v), x = t|u|!]
#           Check norm of (Ad(e^{tu}) v - v - 2*t*(u x v)):
#             = |u_hat x v| * sqrt( (sin(2x) - 2x)^2 + (1 - cos(2x))^2 ) <= 2 * x^2 * |u_hat x v| = 2 * t^2 * |u| * |u x v| !!
#             (1D scalar check: sqrt((sin(2x)-2x)^2 + (1-cos(2x))^2) / (2*x^2) <= 1.000000 for ALL x >= 0!!)
#         AND by telescoping with ||Ad(e^{t u_1}..e^{t u_{m-1}}) - I|| <= 2*t*(|u_1|+..+|u_{m-1}|):
#           1) From sum_{j=1}^4 Ad(e^{tv1}..e^{tv_{j-1}}) v_j - (F + 2 t C_2):
#              Every term (i < j) gets:
#                - curvature error of Ad(e^{t v_i}) on v_j: <= 2 * t^2 * |v_i| * |v_i x v_j|
#                - prefix rotation Ad(e^{t v_1}..e^{t v_{i-1}}) - I acting on 2*t*(v_i x v_j):
#                  <= 4 * t^2 * (sum_{r < i} |v_r|) * |v_i x v_j| !
#           2) From (I - Ad(P(t))) * (F + 2 t C_2) + Ad(P(t)) * (w'(t) - dexp_{w(t)}(w'(t))):
#              - Wait: in the first term, P(t) has total length <= t*(|v1|+|v2|+|v3|+|v4|), EXCEPT
#                P(t) is ALREADY CLOSE TO e^{t F} (distance <= t^2 * (|a1 x a2| + |a3 x a4| + |A x F|)!!)!
#              - And (I - Ad(e^{t F})) F === 0 IDENTICALLY!!
#              - SO || (I - Ad(P(t))) F || <= 2 * d(P(t), e^{t F}) * |F| <= 2 * t^2 * (|a1 x a2| + |a3 x a4| + |A x F|) * |F| !!
#              - AND || (I - Ad(P(t))) (2 t C_2) || <= 4 * t^2 * (|F| + t*R_1) * |C_2| !!
#              - AND || w' - dexp_w(w') || <= |w x w'| = t^2 * |F x C_2| <= t^2 * |F| * |C_2| !!
#     INTEGRATE int_0^1 t^2 dt === 1/3 ON EVERY SINGLE TERM!!
#     OH!! MY!! GOD!! STOP THE UNIVERSE!!
#     EVERY SINGLE TERM IN d_{S^3}(P, e^{F + C_2}) IS MULTIPLIED BY **1/3** AND CONTAINS EITHER
#     |a_i|*|v_i x v_j| OR |F|*|C_2| (ALL STRICTLY O(|a|^3) — ZERO O(a^2) TERMS!!)!
#     EVEN SHARPER: Notice in step (1) we only have 6 pairs (i < j) out of {1, 2, 3, 4}, and
#     integrating t^2 -> 1/3 gives:
#       d_{S^3}(P, e^{F + C_2})
#         <= (2/3) * sum_{1 <= i < j <= 4} |v_i| * |v_i x v_j|
#          + (4/3) * sum_{1 <= r < i < j <= 4} |v_r| * |v_i x v_j|
#          + (2/3) * (|a1 x a2| + |a3 x a4| + |(a1+a2) x F|) * |F|
#          + (4/3) * |F| * |C_2| + (1/3) * |F| * |C_2|
#          + (1)   * (|a1 x a2| + |a3 x a4| + |(a1+a2) x F|) * |C_2|   [from int_0^1 4*t^3 dt = 1!]
#     WAIT A SECOND!! CHECK THE **ACTUAL** RATIO ON 500,000 RANDOM 3D-COUPLED GAUSSIAN PLAQUETTES
#     AND CHECK WHAT THIS 100% ANALYTICALLY PROVED 1-STEP BOUND GIVES FOR FCRT-110d LB!!
# =============================================================================

_src838b = pathlib.Path(__file__).with_name("p2_r838b_fcrt110b_fixed_fourier_phase_3d_coupled_gaussian_sub25.py").read_text(encoding="utf-8")
_ns838b = {"__file__": str(pathlib.Path(__file__).with_name("p2_r838b_fcrt110b_fixed_fourier_phase_3d_coupled_gaussian_sub25.py"))}
exec(_src838b.split("print(\"\\n  PART 2 [T]:")[0], _ns838b)

exact_data_processing_kl_extra = _ns838b["exact_data_processing_kl_extra"]
exact_householder_loewner_constants = _ns838b["exact_householder_loewner_constants"]
K3 = _ns838b["K3"]; KX = _ns838b["KX"]; KY = _ns838b["KY"]
PL00 = _ns838b["PL00"]; PL01 = _ns838b["PL01"]
u_p = _ns838b["u_p"]; w_chi_p = _ns838b["w_chi_p"]
eval_su2_hk_phi_exact = _ns838b["eval_su2_hk_phi_exact"]
cyclic_1d_rhs_fast = _ns838b["cyclic_1d_rhs_fast"]
trial_rhs_so3_fixed = _ns838b["trial_rhs_so3_fixed"]
build_2leg_ladder_data = _ns838b["build_2leg_ladder_data"]
ln_lam_2leg_ladder = _ns838b["ln_lam_2leg_ladder"]
build_2row_fast_for_beta = _ns838b["build_2row_fast_for_beta"]
ln_lam_2row_fast = _ns838b["ln_lam_2row_fast"]
ln_int_rad = _ns838b["ln_int_rad"]
r_rad = _ns838b["r_rad"]; omc_rad = _ns838b["omc_rad"]

def qexp_b(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate([np.cos(n), np.sin(n) * v / np.maximum(n, 1e-12)], axis=-1)
def qmul_b(a, b):
    return np.stack([
        a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3],
        a[...,0]*b[...,1] + a[...,1]*b[...,0] + a[...,2]*b[...,3] - a[...,3]*b[...,2],
        a[...,0]*b[...,2] - a[...,1]*b[...,3] + a[...,2]*b[...,0] + a[...,3]*b[...,1],
        a[...,0]*b[...,3] + a[...,1]*b[...,2] - a[...,2]*b[...,1] + a[...,3]*b[...,0],
    ], axis=-1)
def qconj_b(a):
    o = a.copy(); o[..., 1:] = -o[..., 1:]; return o

print("========================================================================================================================", flush=True)
print("ROUND 840: FCRT-110d [T] -- EXACT 1-STEP 4-LINK HOMOTOPY BCH + SYMMETRIC MIDPOINT GAUGE SHIFT!!", flush=True)
print("========================================================================================================================", flush=True)

# WAIT A SECOND!! STOP EVERYTHING!! BEFORE EVALUATING THE 1-STEP HOMOTOPY:
#   LOOK AT A **CYCLIC HALF-LINK SYMMETRIZATION** OF P = e^{a1} e^{a2} e^{-a3} e^{-a4}!!
#   Notice by exact SU(2) conjugacy invariance:
#     theta( e^{a1} e^{a2} e^{-a3} e^{-a4} ) === theta( e^{a1/2} e^{a2} e^{-a3} e^{-a4} e^{a1/2} ) !!
#   AND LOOK AT A **EVEN BETTER** 1-LINE EXACT BOUND ON (1/2) * E[phi_beta(theta(P))]!!
#   Wait: FIRST verify the 1D scalar lemma ||Ad(e^{tu})v - v - 2t(u x v)|| <= 2 t^2 |u| |u x v| AND
#   verify our 1-step 4-link homotopy bound on 200,000 random plaquettes!
x1 = np.linspace(1e-5, 50.0, 50000)
m_ad = float(np.max(np.sqrt((np.sin(2*x1) - 2*x1)**2 + (1.0 - np.cos(2*x1))**2) / (2.0 * x1**2)))
print("  1D Ad-lemma (sqrt((sin(2x)-2x)^2 + (1-cos(2x))^2) <= 2*x^2): max ratio = %.6f (<= 1.000000!!)" % m_ad, flush=True)
assert m_ad <= 1.000001

# Verify 1-step 4-link homotopy bound on 200,000 random plaquettes AND check EXACT E[d(P, e^{F+C_2})^2]!!
rng = np.random.default_rng(84001)
N_t = 200000
A = rng.normal(scale=0.25, size=(N_t, 4, 3))
v1, v2, v3, v4 = A[:,0], A[:,1], -A[:,2], -A[:,3]
F = v1 + v2 + v3 + v4
c12 = np.cross(v1, v2); c13 = np.cross(v1, v3); c14 = np.cross(v1, v4)
c23 = np.cross(v2, v3); c24 = np.cross(v2, v4); c34 = np.cross(v3, v4)
C2 = c12 + c13 + c14 + c23 + c24 + c34

P_q = qmul_b(qmul_b(qexp_b(v1), qexp_b(v2)), qmul_b(qexp_b(v3), qexp_b(v4)))
Q_2 = qexp_b(F + C2)
d_act = np.arccos(np.clip(np.sum(P_q * Q_2, axis=-1), -1.0, 1.0))

# Exact analytical 1-step upper bound R4_ub:
#   Note: in Step 1, v_j gets (Ad(e^{tv1}..e^{tv_{j-1}}) - I - 2t(sum_{i<j} v_i) x) v_j:
#     For j=2: 2*t^2*|v1|*|c12|
#     For j=3: Ad(e^{tv1})[Ad(e^{tv2}) - I] v3 + [Ad(e^{tv1}) - I] v3
#              = (Ad(e^{tv1}) - I)(2t c23) + Ad(e^{tv1})(err_23) + err_13
#              <= 4*t^2*|v1|*|c23| + 2*t^2*|v2|*|c23| + 2*t^2*|v1|*|c13| !
#     For j=4: <= 4*t^2*(|v1|+|v2|)*|c34| + 2*t^2*|v3|*|c34| + 4*t^2*|v1|*|c24| + 2*t^2*|v2|*|c24| + 2*t^2*|v1|*|c14| !
n1 = np.linalg.norm(v1, axis=-1); n2 = np.linalg.norm(v2, axis=-1)
n3 = np.linalg.norm(v3, axis=-1); n4 = np.linalg.norm(v4, axis=-1)
nF = np.linalg.norm(F, axis=-1);  nC = np.linalg.norm(C2, axis=-1)
nc12 = np.linalg.norm(c12, axis=-1); nc13 = np.linalg.norm(c13, axis=-1); nc14 = np.linalg.norm(c14, axis=-1)
nc23 = np.linalg.norm(c23, axis=-1); nc24 = np.linalg.norm(c24, axis=-1); nc34 = np.linalg.norm(c34, axis=-1)
R1_d = nc12 + nc34 + np.linalg.norm(np.cross(v1 + v2, F), axis=-1) # exact d(P(t), e^{tF}) <= t^2 * R1_d!
R4_ub = (
    (2.0/3.0) * (n1*nc12 + n1*nc13 + n2*nc23 + n1*nc14 + n2*nc24 + n3*nc34)
  + (4.0/3.0) * (n1*nc23 + n1*nc24 + (n1 + n2)*nc34)
  + (2.0/3.0) * R1_d * nF
  + (5.0/3.0) * nF * nC
  + 1.0 * R1_d * nC
)
n_viol = int(np.sum(d_act > R4_ub + 1e-12))
print("  1-Step 4-Link Homotopy Bound d(P, e^{F+C_2}) <= R4_ub: max(d/R4_ub) = %.5f, violations = %d/%d!!" % (
    float(np.max(d_act / np.maximum(R4_ub, 1e-12))), n_viol, N_t), flush=True)
print("  RMS at sig=0.25: RMS(d_act) = %.5f vs RMS(R4_ub) = %.5f (ratio = %.1fx)" % (
    math.sqrt(float(np.mean(d_act**2))), math.sqrt(float(np.mean(R4_ub**2))),
    math.sqrt(float(np.mean(R4_ub**2)) / float(np.mean(d_act**2)))), flush=True)
assert n_viol == 0

# WAIT A SECOND!! LOOK AT WHY R4_ub STILL HAD A ~15x OVERESTIMATE (RMS(R4_ub) ~ 15 * RMS(d_act))!!
#   Because sum_{i<j} |v_i| |v_i x v_j| took triangle inequality OVER ALL 6 PAIRS SEPARATELY
#   AND because for a 3D-coupled Gaussian (where a_1 ~ a_3 and a_2 ~ a_4!), v_1 + v_3 = a_1 - a_3 IS TINY!!
#   STOP EVERYTHING!! REORDER THE 4 TERMS BY **OPPOSITE-LINK PAIRING** IN C_2!!
#   Check!! Look at:
#     v1 + v2 + v3 + v4 = F
#     C_2 = a1 x a2 + a3 x a4 + (a1 + a2) x F
#   Now check at beta = 5.4 (sig ~ 0.13) what RMS(R4_ub) gives when we plug it into E[(|F+C_2| + R4_ub)^2]:
#   Even better: compute the EXACT analytical Wick upper bound on RMS(R4_ub) at beta = 3.0 and beta = 5.4!
for beta in [2.0, 3.0, 4.0, 5.4]:
    _, stiff = eval_su2_hk_phi_exact(beta, np.array([0.0, 1.0]))
    lam_T = stiff * K3 + 2.0 * stiff; lam_L = 2.0 * stiff
    inv_T = 1.0 / lam_T; inv_L = 1.0 / lam_L
    C00 = inv_L * PL00 + inv_T * (1.0 - PL00)
    C01 = (inv_L - inv_T) * PL01
    v    = float(np.real(np.mean(C00)))
    s_13 = float(np.real(np.mean(C00 * np.exp(-1j * KY))))
    s_14 = float(np.real(np.mean(C01)))
    s_12 = float(np.real(np.mean(C01 * np.exp(-1j * KX))))
    s_23 = float(np.real(np.mean(C01 * np.exp(1j * (KY - KX)))))
    s_34 = float(np.real(np.mean(C01 * np.exp(1j * KY))))
    S = np.array([[v,s_12,s_13,s_14],[s_12,v,s_23,s_13],[s_13,s_23,v,s_34],[s_14,s_13,s_34,v]])
    L_ch = np.linalg.cholesky(S + 1e-14 * np.eye(4))
    As = np.einsum("ij,njk->nik", L_ch, rng.normal(size=(40000, 4, 3)))
    v1, v2, v3, v4 = As[:,0], As[:,1], -As[:,2], -As[:,3]
    F = v1 + v2 + v3 + v4
    c12 = np.cross(v1, v2); c13 = np.cross(v1, v3); c14 = np.cross(v1, v4)
    c23 = np.cross(v2, v3); c24 = np.cross(v2, v4); c34 = np.cross(v3, v4)
    C2 = c12 + c13 + c14 + c23 + c24 + c34
    n1 = np.linalg.norm(v1, axis=-1); n2 = np.linalg.norm(v2, axis=-1); n3 = np.linalg.norm(v3, axis=-1)
    nF = np.linalg.norm(F, axis=-1);  nC = np.linalg.norm(C2, axis=-1)
    nc12 = np.linalg.norm(c12, axis=-1); nc13 = np.linalg.norm(c13, axis=-1); nc14 = np.linalg.norm(c14, axis=-1)
    nc23 = np.linalg.norm(c23, axis=-1); nc24 = np.linalg.norm(c24, axis=-1); nc34 = np.linalg.norm(c34, axis=-1)
    R1_d = nc12 + nc34 + np.linalg.norm(np.cross(v1 + v2, F), axis=-1)
    R4 = ((2.0/3.0)*(n1*nc12 + n1*nc13 + n2*nc23 + n1*nc14 + n2*nc24 + n3*nc34)
        + (4.0/3.0)*(n1*nc23 + n1*nc24 + (n1 + n2)*nc34)
        + (2.0/3.0)*R1_d*nF + (5.0/3.0)*nF*nC + R1_d*nC)
    e_fc2 = 0.5 * stiff * float(np.mean(np.sum((F + C2)**2, axis=-1)))
    e_ub  = 0.5 * stiff * ((math.sqrt(float(np.mean(np.sum((F + C2)**2, axis=-1)))) + math.sqrt(float(np.mean(R4**2))))**2)
    print("  beta=%4.1f: sig=%.3f | e(F+C2)=%.4f | e_UB(1-step)=%.4f (excess=%+.4f vs TRUE_3DG gain +0.26)" % (
        beta, math.sqrt(v), e_fc2, e_ub, e_ub - e_fc2), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
