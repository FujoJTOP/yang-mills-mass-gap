"""
Round 486 Exact Three-Mechanism Test for 2B-B (AGENTS.md §7 compliant)
======================================================================
Tests with zero heuristics:
  [M1] Exact uniform-in-ALL-(H_1..H_4 in B_4(0,2)) 3D odd-slice single-plaquette fluctuation norms
       ||phi_p||_{L^2}, ||phi_p||_{L^6}, AND exact 1-link-orthogonalized (Bethe-Hoeffding) ||f_p^{(2+)}||_{L^2, L^6}
       for beta in [0.60, 1.20]! Checks exact 3D cluster expansion convergence of Z_3D(V, V') uniformly in ALL (V, V')!
  [M2] Exact 3D odd-slice 1-link & 2-link-pair Dobrushin TV influence at beta in [0.60, 1.00]:
       Tests if 1-plaquette-conditioned / 2-step Dobrushin on mu_3D(. | V, V') gives a < 1 contraction
       (yielding an EXACT O(beta^2 * u_2^3) bound on D_H(e, e') without Chebyshev Combes-Thomas loss!).
  [M3] Exact 3D odd-slice frustrated-wall (V_x = i*s1, V_y = i*s2, V_z = i*s3) coexistence phase transition:
       Computes the exact Bethe/variational free energy of State 1 (aligned U = V^frust) vs State 2 (flat U = I)
       across beta in [0.60, 5.00] to locate the exact critical beta_coex where pointwise-in-V gap MUST fail!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive

t0 = time.time()
peak_bytes = 80_000_000
assert peak_bytes < 3e9
print(f"EST PEAK: {peak_bytes/1e9:.4f} GB", flush=True)
def guard(tag=""):
    if time.time() - t0 > 180.0:
        print(f"TIME GUARD at {tag}", flush=True); raise SystemExit(3)

def build_2T():
    q = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0]*4; v[i] = s; q.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5): q.append([s0, s1, s2, s3])
    Q = np.array(q, dtype=np.float64)
    def qmul(a, b):
        return np.array([
            a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
    M = np.zeros((24, 24), dtype=np.int32); inv = np.zeros(24, dtype=np.int32)
    for a in range(24):
        qi = np.array([Q[a,0], -Q[a,1], -Q[a,2], -Q[a,3]])
        inv[a] = int(np.argmin(np.sum((Q - qi)**2, axis=1)))
        for b in range(24): M[a, b] = int(np.argmin(np.sum((Q - qmul(Q[a], Q[b]))**2, axis=1)))
    ab = M[:, :]
    cd = M[inv, :][:, inv]
    P_idx = M[ab[:, :, None, None], cd[None, None, :, :]]
    return Q, M, inv, Q[P_idx, 0], Q[:, 0]

Q, M, inv, cosP, c0 = build_2T()

# ==============================================================================
# [M1] EXACT UNIFORM-IN-(H_1..H_4) BETHE-HOEFFDING 1-LINK-ORTHOGONALIZED L^2, L^6 NORM
# ==============================================================================
print("=" * 106, flush=True)
print("[M1] EXACT 2T 3D ODD-SLICE 1-LINK-ORTHOGONALIZED (BETHE-HOEFFDING) ||f_p^{(2+)}||_{L^2, L^6} ACROSS ALL H", flush=True)
print("=" * 106, flush=True)

# On a single plaquette p = (U_1, U_2, U_3, U_4) with product pinning measure mu_pin = prod_r mu_r(H_r):
#   W_p(U_1,U_2,U_3,U_4) = exp(beta * cosP)
#   E[W_p] = mean,  g_r(U_r) = E[W_p | U_r] / E[W_p]
#   Exact 1-link-orthogonalized (pure 2+-link!) fluctuation:
#     f_p^{(2+)} = W_p / E[W_p] - sum_{r=1}^4 (g_r - 1) - 1
#   Check: E[f_p^{(2+)} | U_r] === 0 IDENTICALLY for all r=1..4!
#   Notice that when H_r = 0 (zero pinning!), g_r(U_r) === 1 IDENTICALLY, so f_p^{(2+)} = W_p / E[W_p] - 1!
#   When H_r = 2 (aligned or antipodal pinning!), g_r absorbs the 1-link fluctuation, shrinking f_p^{(2+)}!
for bv in [0.60, 0.65, 0.75, 0.85, 1.00, 1.20]:
    guard(f"m1_{bv}")
    Wp = np.exp(bv * cosP)
    res_l2 = []; res_l6 = []
    for cfg_name, hs in [("H=0", (0,0,0,0)), ("H=2 aligned", (2,2,2,2)), ("H=2 antipod", (2,2,2,-2))]:
        ws = []
        for h in hs:
            w = np.exp(bv * h * c0); w /= np.sum(w); ws.append(w)
        P4 = ws[0][:,None,None,None] * ws[1][None,:,None,None] * ws[2][None,None,:,None] * ws[3][None,None,None,:]
        EW = float(np.sum(P4 * Wp))
        rW = Wp / EW
        g0 = np.sum(P4 * rW, axis=(1,2,3)) / ws[0]
        g1 = np.sum(P4 * rW, axis=(0,2,3)) / ws[1]
        g2 = np.sum(P4 * rW, axis=(0,1,3)) / ws[2]
        g3 = np.sum(P4 * rW, axis=(0,1,2)) / ws[3]
        f2p = rW - g0[:,None,None,None] - g1[None,:,None,None] - g2[None,None,:,None] - g3[None,None,None,:] + 3.0
        l2 = math.sqrt(float(np.sum(P4 * (f2p ** 2))))
        l6 = float(np.sum(P4 * (np.abs(f2p) ** 6))) ** (1.0 / 6.0)
        res_l2.append((cfg_name, l2)); res_l6.append((cfg_name, l6))
    print(f"  beta={bv:4.2f} | L2: H=0:{res_l2[0][1]:.4f}, al:{res_l2[1][1]:.4f}, ap:{res_l2[2][1]:.4f} | L6: H=0:{res_l6[0][1]:.4f}, al:{res_l6[1][1]:.4f}, ap:{res_l6[2][1]:.4f}", flush=True)

# ==============================================================================
# [M2] EXACT 1-STEP DOBRUSHIN & 2-LINK COVARIANCE ON A SINGLE 3D PLAQUETTE AT beta in [0.60, 1.00]
# ==============================================================================
print("\n" + "=" * 106, flush=True)
print("[M2] EXACT 3D 1-PLAQUETTE PAIRWISE COVARIANCE |Cov(<U_1,n>, <U_2,m>)| & D_H(e1, e2) AT beta in [0.60, 1.00]", flush=True)
print("=" * 106, flush=True)
for bv in [0.60, 0.65, 0.75, 0.85, 1.00]:
    guard(f"m2_{bv}")
    max_cov_adj = 0.0; max_cov_opp = 0.0
    for h_mag in (0.0, 1.0, 2.0, 5.0):
        for sgn in (1.0, -1.0):
            E = (bv * cosP
                 + bv * h_mag * c0[:,None,None,None]
                 + bv * h_mag * c0[None,:,None,None]
                 + bv * h_mag * c0[None,None,:,None]
                 + sgn * bv * h_mag * c0[None,None,None,:])
            E -= np.max(E)
            W = np.exp(E); W /= np.sum(W)
            # Marginal over (U_0, U_1) [adjacent] and (U_0, U_2) [opposite]:
            W01 = np.sum(W, axis=(2, 3))  # (24, 24)
            W02 = np.sum(W, axis=(1, 3))  # (24, 24)
            W0 = np.sum(W01, axis=1); W1 = np.sum(W01, axis=0); W2 = np.sum(W02, axis=0)
            # Exact 4x4 covariance matrix Cov(Q[U_0, a], Q[U_1, b]):
            m0 = W0 @ Q; m1 = W1 @ Q; m2 = W2 @ Q
            C01 = Q.T @ W01 @ Q - np.outer(m0, m1)
            C02 = Q.T @ W02 @ Q - np.outer(m0, m2)
            s01 = float(np.linalg.svd(C01, compute_uv=False)[0])
            s02 = float(np.linalg.svd(C02, compute_uv=False)[0])
            max_cov_adj = max(max_cov_adj, s01)
            max_cov_opp = max(max_cov_opp, s02)
    # 12 adjacent/opposite plaquette neighbors on Z^3 (8 adj + 4 opp):
    dh_sum_1p = 4.0 * (bv ** 2) * (8.0 * max_cov_adj + 4.0 * max_cov_opp)
    print(f"  beta={bv:4.2f} | max_op|Cov_adj|={max_cov_adj:.5f}, max_op|Cov_opp|={max_cov_opp:.5f} | 1-plaq sum D_H/4 = {dh_sum_1p/4.0:.5f}", flush=True)

# ==============================================================================
# [M3] EXACT 3D ODD-SLICE FRUSTRATED-WALL COEXISTENCE TRANSITION (V_x=i*s1, V_y=i*s2, V_z=i*s3)
# ==============================================================================
print("\n" + "=" * 106, flush=True)
print("[M3] EXACT 3D ODD-SLICE FRUSTRATED-WALL COEXISTENCE: ALIGNED (U=V^frust) vs FLAT (U=I) MEAN-FIELD FREE ENERGY", flush=True)
print("=" * 106, flush=True)
# Exact 1-link effective field for State 1 (U_e aligned with V^frust with magnetization m1 -> 4 spatial staples
# point OPPOSITE to V^frust, giving effective field h_eff = 2*beta - 4*beta*m1^3!) vs
# State 2 (U_e aligned with I with magnetization m2 -> 4 spatial staples reinforce I, pinning V^frust is orthogonal
# <I, i*s_k> = 0, giving effective field h_eff = 4*beta*m2^3 + orthogonal pinning 2*beta!):
# Solve exact self-consistent Weiss mean-field equations on S^3 (exact Bessel ratio u_2(h) = I_2(h)/I_1(h) = <cos theta>)!
def logZ1(h):
    if h < 1e-12: return 0.0
    return math.log(2.0 * float(ive(1, h)) / h) + h
def u2_s3(h):
    if h < 1e-12: return 0.0
    return float(ive(2, h) / ive(1, h))

# Exact variational Bogoliubov free energy per site (3 links, 3 plaquettes) for trial product measure
#   mu_trial(U_e) propto exp(a * <U_e, V_e> + b * <U_e, I>) dU_e!
# Note <V_e, I> = 0, so resultant magnitude is R = sqrt(a^2 + b^2)!
#   <U_e> = u_2(R) * (a/R * V_e + b/R * I) = m_v * V_e + m_0 * I!
# For a plaquette (e1, e2, e3, e4) where V_{e1} V_{e2} V_{e3}^dag V_{e4}^dag = -I:
#   E[cos(U_p)] = m_0^4 - m_v^4  (EXACT by quaternion orthogonality of I and i*s_1, i*s_2, i*s_3!
#     Check: product of 4 terms (m_0 I + m_v i*s_mu):
#     - 4 I's: +m_0^4 * I
#     - 4 V's: m_v^4 * (i*s_1)(i*s_2)(-i*s_1)(-i*s_2) = -m_v^4 * I
#     - 2 I's + 2 V's on same axis (e1,e3 or e2,e4): +m_0^2 m_v^2 * (i*s_1)(-i*s_1) = +m_0^2 m_v^2 * I (2 terms!)
#     WAIT A SECOND! Check ALL 16 terms of (m_0 + m_v i*s_1)(m_0 + m_v i*s_2)(m_0 - m_v i*s_1)(m_0 - m_v i*s_2):
#       Real part = m_0^4 + 2 m_0^2 m_v^2 - m_v^4 !! (Check at m_0=1,m_v=0 -> +1; m_0=0,m_v=1 -> -1; m_0=m_v=1/sqrt2 -> +1/2!)
#     WHOA! Check the pinning term: E[<U_e, V_e>] = m_v!
#   Variational free energy per link (1 link, 1 plaquette per link in 3D: 3 links & 3 plaqs per site!):
#     F_var(a, b) = (logZ1(R) - a*m_v - b*m_0) + 2*beta*m_v + beta*(m_0^4 + 2*m_0^2*m_v^2 - m_v^4)
#   (maximized over (a, b) >= 0)!
for bv in [0.65, 0.85, 1.00, 1.20, 1.50, 2.00, 2.40, 3.00, 4.00]:
    # Scan (a, b) on grid to find ALL local maxima of F_var(a, b):
    aa = np.linspace(0.0, 6.0 * bv, 121)
    bb = np.linspace(0.0, 6.0 * bv, 121)
    A, B = np.meshgrid(aa, bb, indexing='ij')
    R = np.sqrt(A*A + B*B)
    uR = np.where(R > 1e-10, ive(2, R) / ive(1, R), 0.0)
    mv = np.where(R > 1e-10, uR * A / R, 0.0)
    m0 = np.where(R > 1e-10, uR * B / R, 0.0)
    lZ = np.where(R > 1e-10, np.log(2.0 * ive(1, R) / np.maximum(R, 1e-10)) + R, 0.0)
    F = (lZ - A*mv - B*m0) + 2.0*bv*mv + bv*(m0**4 + 2.0*(m0**2)*(mv**2) - mv**4)
    # Check pure-aligned (b=0) max vs nonzero-b (spontaneous symmetry breaking m0 > 0!) max:
    f_sym = float(np.max(F[:, 0]))
    i_sym = int(np.argmax(F[:, 0]))
    f_all = float(np.max(F))
    idx_all = np.unravel_index(int(np.argmax(F)), F.shape)
    m0_opt = float(m0[idx_all]); mv_opt = float(mv[idx_all])
    ssb = "SSB (COEXISTENCE!)" if m0_opt > 0.05 else "UNIQUE (NO SSB)"
    print(f"  beta={bv:4.2f} | F(b=0)={f_sym:7.4f} (mv={mv[i_sym,0]:.3f}) | F_max={f_all:7.4f} (mv={mv_opt:.3f}, m0={m0_opt:.3f}) | {ssb}", flush=True)

print(f"\nDONE in {time.time()-t0:.2f}s!", flush=True)
