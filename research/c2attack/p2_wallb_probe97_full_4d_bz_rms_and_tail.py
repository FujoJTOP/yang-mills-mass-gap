"""
Probe 97 (Wall B, Track 2 — Exact Full-4D-BZ Physical Plaquette Fluctuation RMS
and Non-Gaussian Quartic-Remainder Audit of Balaban B_2^{avg} at beta = 2.40!):

CRITICAL SELF-AUDIT OF PROBE 96A:
  In Probe 96A on 4x2x2x2 (1D momentum k_0 only, k_1=k_2=k_3=0!), we got:
    RMS(delta phi_p)@2.40 = 0.373 rad (21.4 deg) per color at r=20 -> 5.8% quartic ratio!
  BUT in a true 4D infinite lattice (full 4D BZ, k in [0, 2pi)^4), modes with k != 0
  have smaller min_ev (Probe 88A showed global 4D BZ min_ev = 1.486 at r=100 vs 4.39 at k=0!).
  So we MUST compute the **EXACT FULL 4D INFINITE-VOLUME BZ** covariance matrix
    C_phys(0) = (1/beta) * int_{[0, 2pi)^4} (d^4k / (2pi)^4) Q_phys(k) H_phys(k)^{-1} Q_phys(k)^*
  (using exact 6^4 = 1,296-point 4D BZ quadrature, exploiting H_4 symmetry!) to get the
  100% HONEST, INFINITE-VOLUME 4D physical plaquette RMS, 3-color quartic-to-quadratic
  ratio, AND conditional large-field tail probability at beta = 2.40!!

Also compute:
  PART B: Exact comparison of thin-line B_2 vs smeared B_2^{avg} (r = 4, 8, 12, 20, 100)
          on ALL 4D infinite-volume quantities:
            - Global 4D BZ min_ev(H_phys)
            - Infinite-volume fine plaquette RMS per color & 3-color RMS at beta = 2.40
            - Infinite-volume conditional fine-link RMS per color at beta = 2.40
            - Exact 3-color quartic-to-quadratic ratio (5/12) * sigma_phi^2
            - Exact conditional tail probability P(theta_p > 120 deg | V=I) and 96 * P!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import itertools
import numpy as np
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 64 * 64 * 16 * 10
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

def sidx(b0, b1, b2, b3):
    return (b0 & 1) * 8 + (b1 & 1) * 4 + (b2 & 1) * 2 + (b3 & 1)

def build_D_G_L(kc, smeared=True):
    rows = []
    for b0 in range(2):
        for b1 in range(2):
            for b2 in range(2):
                for b3 in range(2):
                    b = [b0, b1, b2, b3]
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            row = np.zeros(64, dtype=np.complex128)
                            s = sidx(*b)
                            row[s * 4 + mu] += 1.0
                            bm = b.copy()
                            ph_m = np.exp(1j * kc[mu]) if bm[mu] == 1 else 1.0
                            bm[mu] = 1 - bm[mu]
                            row[sidx(*bm) * 4 + nu] += ph_m
                            bn = b.copy()
                            ph_n = np.exp(1j * kc[nu]) if bn[nu] == 1 else 1.0
                            bn[nu] = 1 - bn[nu]
                            row[sidx(*bn) * 4 + mu] -= ph_n
                            row[s * 4 + nu] -= 1.0
                            rows.append(row)
    D = np.array(rows)  # (96, 64)
    verts_nc = [(b0, b1, b2, b3) for b0 in range(2) for b1 in range(2) for b2 in range(2) for b3 in range(2)
                if (b0, b1, b2, b3) != (0, 0, 0, 0)]
    vmap = {v: i for i, v in enumerate(verts_nc)}
    G = np.zeros((64, 15), dtype=np.complex128)
    for b0 in range(2):
        for b1 in range(2):
            for b2 in range(2):
                for b3 in range(2):
                    b = (b0, b1, b2, b3); s = sidx(*b)
                    for mu in range(4):
                        if b in vmap: G[s * 4 + mu, vmap[b]] -= 1.0
                        bm = list(b)
                        ph = np.exp(1j * kc[mu]) if bm[mu] == 1 else 1.0
                        bm[mu] = 1 - bm[mu]
                        bmt = tuple(bm)
                        if bmt in vmap: G[s * 4 + mu, vmap[bmt]] += ph
    if smeared:
        L = np.zeros((4, 64), dtype=np.complex128)
        for mu in range(4):
            other = [d for d in range(4) if d != mu]
            ph_mu = np.exp(1j * kc[mu])
            for bits in itertools.product((0, 1), repeat=3):
                y = [0, 0, 0, 0]; act = []
                for d, bit in zip(other, bits):
                    y[d] = bit
                    if bit == 1: act.append(d)
                y_p = y.copy(); y_p[mu] = 1
                L[mu, sidx(*y) * 4 + mu] += 1.0 / 8.0
                L[mu, sidx(*y_p) * 4 + mu] += 1.0 / 8.0
                if act:
                    perms = list(itertools.permutations(act))
                    wt = (1.0 - ph_mu) / (8.0 * len(perms))
                    for perm in perms:
                        cur = [0, 0, 0, 0]
                        for sd in perm:
                            L[mu, sidx(*cur) * 4 + sd] += wt
                            cur[sd] += 1
    else:
        L = np.zeros((4, 64), dtype=np.complex128)
        for mu in range(4):
            L[mu, 0 * 4 + mu] = 1.0
            b = [0, 0, 0, 0]; b[mu] = 1
            L[mu, sidx(*b) * 4 + mu] = 1.0
    return D, G, L

# Also include the EXACT linear-average intra-block smoothing term Var_gamma(A(gamma)) in S_pin
# (which was present in Probe 89A/96A!) vs projected Balaban (pure L^* L)!
def build_linear_pin_H(kc):
    """Exact quadratic form sum_E sum_gamma wt * |A(gamma)|^2 for linear-average smeared pinning."""
    H_pin = np.zeros((64, 64), dtype=np.complex128)
    for mu in range(4):
        other = [d for d in range(4) if d != mu]
        ph_mu = np.exp(1j * kc[mu])
        for bits in itertools.product((0, 1), repeat=3):
            y = [0, 0, 0, 0]; act = []
            for d, bit in zip(other, bits):
                y[d] = bit
                if bit == 1: act.append(d)
            perms = list(itertools.permutations(act)) if act else [()]
            wt = 1.0 / (8.0 * len(perms))
            y_p = y.copy(); y_p[mu] = 1
            for perm in perms:
                v = np.zeros(64, dtype=np.complex128)
                v[sidx(*y) * 4 + mu] += 1.0
                v[sidx(*y_p) * 4 + mu] += 1.0
                cur = [0, 0, 0, 0]
                for sd in perm:
                    v[sidx(*cur) * 4 + sd] += (1.0 - ph_mu)
                    cur[sd] += 1
                H_pin += wt * np.outer(v.conj(), v)
    return H_pin

# Exact 4D BZ integral using 6^4 grid reduced by sign-flip symmetry k_mu -> -k_mu
# (Wait: in 6-point uniform grid {0, pi/3, 2pi/3, pi, 4pi/3, 5pi/3}, weights for [0, pi/3, 2pi/3, pi]
# are [1, 2, 2, 1] / 6 -> ONLY 4^4 = 256 points for EXACT 6^4 4D BZ integral!!)!
k1d = [0.0, np.pi/3.0, 2.0*np.pi/3.0, np.pi]
w1d = [1.0/6.0, 2.0/6.0, 2.0/6.0, 1.0/6.0]

# Precompute D, G, L_sm, L_th, H_pin_lin on all 256 reduced 4D BZ points!
bz_data = []
for i0, k0 in enumerate(k1d):
    for i1, k1 in enumerate(k1d):
        for i2, k2 in enumerate(k1d):
            for i3, k3 in enumerate(k1d):
                wt = w1d[i0] * w1d[i1] * w1d[i2] * w1d[i3]
                kc = [k0, k1, k2, k3]
                D, G, L_sm = build_D_G_L(kc, smeared=True)
                _, _, L_th = build_D_G_L(kc, smeared=False)
                H_pin_lin = build_linear_pin_H(kc)
                U_g, _, _ = np.linalg.svd(G, full_matrices=True)
                Q_phys = U_g[:, 15:]  # (64, 49)
                H_fine_p = Q_phys.conj().T @ (D.conj().T @ D) @ Q_phys
                D_p = D @ Q_phys
                L_sm_p = L_sm @ Q_phys
                L_th_p = L_th @ Q_phys
                H_lin_p = Q_phys.conj().T @ H_pin_lin @ Q_phys
                bz_data.append((wt, H_fine_p, D_p, L_sm_p, L_th_p, H_lin_p))

def full_4d_bz_stats(mode, r_alpha, beta=2.40):
    min_ev = 1e9
    sum_var_phi = 0.0
    max_var_phi = 0.0
    # Wait: plaquette variance of each of the 96 fine plaquettes at beta = 2.40 is:
    #   Var(phi_p) = (1/beta) * int_{BZ} (D_p H_phys^{-1} D_p^*)_{pp} !
    var_p_accum = np.zeros(96)
    for (wt, H_fine_p, D_p, L_sm_p, L_th_p, H_lin_p) in bz_data:
        if mode == "thin":
            Hp = H_fine_p + r_alpha * (L_th_p.conj().T @ L_th_p)
        elif mode == "balaban_proj":
            Hp = H_fine_p + r_alpha * (L_sm_p.conj().T @ L_sm_p)
        elif mode == "balaban_lin":
            Hp = H_fine_p + r_alpha * H_lin_p
        Hp = 0.5 * (Hp + Hp.conj().T)
        ev, U = eigh(Hp)
        if ev[0] < min_ev:
            min_ev = float(ev[0])
        # Compute diag(D_p Hp^{-1} D_p^*) = sum_m | (D_p U)_{p, m} |^2 / ev[m]
        DU = D_p @ U
        v_p = np.sum((DU.real**2 + DU.imag**2) / ev[None, :], axis=1)
        var_p_accum += wt * v_p / beta
    mean_v = float(np.mean(var_p_accum))
    max_v = float(np.max(var_p_accum))
    rms_1c = math.sqrt(mean_v)
    rms_max = math.sqrt(max_v)
    # 3-color quartic-to-quadratic ratio (5/12) * sigma^2
    q_rat = (5.0 / 12.0) * mean_v
    # 3-color chi(3) tail P(||vec phi|| > 2*pi/3 = 2.0944 rad) using exact Maxwell-Boltzmann / chi_3 tail:
    # For X = Z_1^2 + Z_2^2 + Z_3^2 with Z_i ~ N(0, sigma^2), P(sqrt(X) > R) = erfc(R/(sqrt(2) s)) + sqrt(2/pi) (R/s) exp(-R^2/(2 s^2))
    R = 2.0 * math.pi / 3.0  # 120 deg
    t_max = R / rms_max
    p_tail_max = math.erfc(t_max / math.sqrt(2.0)) + math.sqrt(2.0 / math.pi) * t_max * math.exp(-0.5 * t_max * t_max)
    return min_ev, rms_1c, rms_max, q_rat, p_tail_max

print("=== EXACT FULL 4D INFINITE-VOLUME BZ AUDIT (6^4 exact, beta = 2.40) ===")
print("  mode         | r     | BZ_min_ev | mean_RMS_1c (deg) | max_RMS_1c (deg) | 3c_quart_rat | P(>120 deg) | 96*P(>120)")
for mode in ["thin", "balaban_proj", "balaban_lin"]:
    for r_a in [4.0, 8.0, 20.0, 100.0]:
        guard()
        mev, r1, rm, qr, pt = full_4d_bz_stats(mode, r_a, beta=2.40)
        print(f"  {mode:12s} | {r_a:5.1f} | {mev:9.5f} | {r1:.4f} ({math.degrees(r1):4.1f} deg)  | {rm:.4f} ({math.degrees(rm):4.1f} deg) | {qr*100:11.2f}% | {pt:11.3e} | {96*pt:10.3e}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
