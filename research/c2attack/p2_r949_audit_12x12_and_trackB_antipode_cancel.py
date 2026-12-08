import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
import fcrt_core as fc

t0 = time.time()
peak_bytes = 80_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# 1) AUDIT fc.exact_12x12_plaq_hess AGAINST CENTRAL FINITE DIFFERENCE!
beta_t = 5.4
rng = np.random.default_rng(123)
Qs = []
for _ in range(4):
    u = rng.normal(size=3); u /= np.linalg.norm(u)
    Qs.append(fc.qexp(0.18 * u))
H_an = fc.exact_12x12_plaq_hess(Qs[0], Qs[1], Qs[2], Qs[3], beta_t)
def eval_p(x):
    Qp = [fc.qmul(Qs[j], fc.qexp(x[3*j:3*j+3])) for j in range(4)]
    P = fc.qmul(fc.qmul(Qp[0], Qp[1]), fc.qmul(fc.qconj(Qp[2]), fc.qconj(Qp[3])))
    return fc.exact_phi_beta(beta_t, fc.qangle(P))
eps = 1e-4; f0 = eval_p(np.zeros(12))
H_fd = np.zeros((12, 12))
for i in range(12):
    ei = np.zeros(12); ei[i] = eps
    H_fd[i, i] = (eval_p(ei) - 2*f0 + eval_p(-ei)) / (eps*eps)
    for j in range(i+1, 12):
        ej = np.zeros(12); ej[j] = eps
        v = (eval_p(ei+ej) - eval_p(ei-ej) - eval_p(-ei+ej) + eval_p(-ei-ej)) / (4*eps*eps)
        H_fd[i, j] = H_fd[j, i] = v
print("  [AUDIT 12x12]: max|H_an - H_fd| = %.3e (rel = %.3e)" % (
    float(np.max(np.abs(H_an - H_fd))), float(np.max(np.abs(H_an - H_fd))) / float(np.max(np.abs(H_fd)))), flush=True)

# Check why 4eq_0.120 gave -0.1131: check H_an at 4eq_0.120 with beta=270!
e1 = np.array([1., 0., 0.])
q12 = [fc.qexp(0.12*e1), fc.qexp(0.12*e1), fc.qexp(-0.12*e1), fc.qexp(-0.12*e1)]
H12_270 = fc.exact_12x12_plaq_hess(q12[0], q12[1], q12[2], q12[3], 270.0)
st270 = fc.exact_hk_stiff(270.0)
print("  [AUDIT 4eq_0.120 @ beta=270]: min_eig(H_plaq)/st = %+.5f (need > -0.50 for 1/4*2*st = +0.50!)" % (
    float(np.linalg.eigvalsh(H12_270)[0]) / st270), flush=True)
# Check ALL radii r in [0.08, 0.14] for 4eq:
for r in [0.08, 0.09, 0.10, 0.105, 0.11, 0.12]:
    qr = [fc.qexp(r*e1), fc.qexp(r*e1), fc.qexp(-r*e1), fc.qexp(-r*e1)]
    ev_p = float(np.linalg.eigvalsh(fc.exact_12x12_plaq_hess(qr[0], qr[1], qr[2], qr[3], 270.0))[0]) / st270
    print("    4eq r=%.3f (r_P=%.3f): min_eig(H_plaq)/st = %+.5f  => M_12/st = %+.5f" % (r, 4*r, ev_p, ev_p + 0.5), flush=True)

# 2) MASSIVE TRACK B DISCOVERY CHECK: EXACT ANTIPODE BEHAVIOUR OF F_HK(r_P) * IP_exact!!
#    In FCRT-117, for spatial plaquette P = Q_1 Q_2 Q_3^dag Q_4^dag, the shift on Q_1 is:
#      xi_1(Q_2) = -(n x q_2) / |q_2|^2   (with unit axis n = e_3, perpendicular projection!).
#    The EXACT plaquette derivative is:
#      -d/deps phi_beta(r_P) = (phi'(r_P) / sin r_P) * d/deps cos(r_P)
#                            = stiff * F_HK(r_P) * (sin(r_2_perp) * IP_raw) ...
#    WAIT: compute the EXACT ratio F_HK(r_P) * IP_exact AND check if IP_exact vanishes at r_P -> pi!!
print("\n  [TRACK B ANTIPODE CHECK]: Exact 200,000-sample SU(2)^4 distribution of (r_P, IP_exact, F_HK(r_P)*IP_exact):", flush=True)
N = 200000
Q = rng.normal(size=(N, 4, 4)); Q /= np.linalg.norm(Q, axis=-1, keepdims=True)
Q1, Q2, Q3, Q4 = Q[:, 0], Q[:, 1], Q[:, 2], Q[:, 3]
# Recall exact FCRT-117 IP formula:
#   P = Q1 Q2 Q3^dag Q4^dag, shift Q1 -> exp(eps * xi_1) Q1 with xi_1 = -(e3 x q2) / |q2|^2 ...
#   Under Q1 -> (1 + eps*(0, xi_1)) Q1:
#     d/deps Re(Q1 Q2 Q3^dag Q4^dag) = Re( (0, xi_1) P ) = - xi_1 . P_vec = - xi_1 . (sin(r_P) * n_P)!
#   WAIT A SECOND!! Look at the FCRT-117 averaged bilinear form:
#     Average over n in {e1, e2, e3} (isotropy):
#     At small eps, E[ (d/deps cos r_P) * (-d/deps S_bg) ] -> in FCRT-67/117:
#       d/deps cos r_P |_{xi_1 = -(n x q2)} = (n x q2) . P_vec = n . (q2 x P_vec)!
#     And in FCRT-117, dividing by |q2_perp|^2 = |n x q2|^2 gives:
#       IP_FCRT117 = [ (n x q2) . P_vec ] / |n x q2|^2  (Wait: for the background term it's q_2 / |q_2|^2!)
#     WAIT: CHECK THE EXACT FORMULA OF ip_ex IN FCRT-117 (p2_r869 line 65):
#       ip_ex = c1*c3*c4 + c4 * (q1 . M(q2) q3)  =  (1 / |q2|^2) * [ (n x q2) . P_vec_odd_in_q2 ]!!
#     Let's compute BOTH P = Q1 Q2 Q3^dag Q4^dag AND P_flip = Q1 Q2^dag Q3^dag Q4^dag!
#     Because the FCRT-117 shift is EVEN under Q2 -> Q2^dag (q2 -> -q2), ONLY the part of
#     (phi'(r_P)/sin r_P) * ((n x q2) . P_vec) that is EVEN in q2 survives Q2 <-> Q2^dag!!
#     HOLD EVERYTHING!! COMPUTE EXACTLY FOR beta = 1.50 AND beta = 1.00:
#       Term(P) = (F_HK(r_P) * (n x q2) . P_vec) / |n x q2|^2
#       AND its Q2 <-> Q2^dag average: (1/2)*(Term(Q2) + Term(Q2^dag)) !!
P_plus = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
P_minus = fc.qmul(fc.qmul(Q1, fc.qconj(Q2)), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
rPp = fc.qangle(P_plus); rPm = fc.qangle(P_minus)
# Choose n = e3 = (0,0,1): n x q2 = (-q2_y, q2_x, 0), |n x q2|^2 = q2_x^2 + q2_y^2!
nxq2 = np.stack([-Q2[:, 2], Q2[:, 1], np.zeros(N)], axis=-1)
denom = Q2[:, 1]**2 + Q2[:, 2]**2
mask = denom > 1e-3  # exclude tiny measure set around axis
# For Wilson (F_HK === 1): average (1/2)*( (nxq2 . P_plus_vec) + (-nxq2 . P_minus_vec) ) / denom!
# Wait: check sign! Under Q2 -> Q2^dag, q2 -> -q2 so nxq2 -> -nxq2!
num_W = 0.5 * (np.sum(nxq2 * P_plus[:, 1:], -1) - np.sum(nxq2 * P_minus[:, 1:], -1)) / np.where(mask, denom, 1.0)
for b in [1.00, 1.50, 2.00]:
    _, _, Fp_p, st = fc.exact_hk_phi_and_Fp(b, rPp)
    _, _, Fp_m, _  = fc.exact_hk_phi_and_Fp(b, rPm)
    num_HK = 0.5 * (Fp_p * np.sum(nxq2 * P_plus[:, 1:], -1) - Fp_m * np.sum(nxq2 * P_minus[:, 1:], -1)) / np.where(mask, denom, 1.0)
    # Also check UN-SYMMETRIZED: F_HK(r_P) * ((nxq2 . P_vec)/denom) vs ((nxq2 . P_vec)/denom) when r_P > 2.5!
    # Wait: what is the EXACT difference (num_HK - num_W) when r_P is large?!
    diff = (num_HK - num_W)[mask]
    # Check correlation with r_P > 2.5:
    big = mask & ((rPp > 2.5) | (rPm > 2.5))
    print("  beta=%.2f | mean(W)=%+.4f, mean(HK)=%+.4f | on r_P>2.5: min(W)=%+.3f, min(HK)=%+.3f, max(dF)=%.2f, min(HK-W)=%+.3f, mean(HK-W)=%+.4f" % (
        b, float(np.mean(num_W[mask])), float(np.mean(num_HK[mask])),
        float(np.min(num_W[big])), float(np.min(num_HK[big])),
        float(np.max(Fp_p[big] - 1.0)), float(np.min((num_HK - num_W)[big])), float(np.mean((num_HK - num_W)[big]))), flush=True)

print("DONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
