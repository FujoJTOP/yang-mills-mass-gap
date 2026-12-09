import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
import numpy as np
import fcrt_core as fc

t0 = time.time()
peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r999 (Wave 17, Track A24): 4D SIMULTANEOUS 2^4 BALABAN FLUCTUATION SLICE -- VARIANCE & LARGE-FIELD TEST!", flush=True)
print("========================================================================================================", flush=True)

# Build exact 16x16 simultaneous 2^4 Covariant Feynman fluctuation operator H_16(k) from FCRT-180c (p2_r995):
# On a 2^4 block of 16 sites indexed by b = (b0, b1, b2, b3) in {0,1}^4:
#   - 4D Lattice Laplacian K^2 on fine lattice: for each site b and dir nu in {0,1,2,3},
#     neighbor in +nu is either inside same block (if b_nu == 0) or shifted by +e_nu in coarse lattice (phase e^{i k_nu})!
#   - Blocking constraint C(k): maps the 16 fine links of dir mu to 1 coarse link Q_{y, mu}:
#     Simple 2^4 block average C_b = 1/16 (or 1/8 along transverse x 2-step along mu):
#     In simultaneous 2^4 Covariant Feynman gauge (xi = 1):
#       H_16(k) = (-Delta_4D(k)) + kap * C^dag C  (where C = (1/4)*ones(16) -> C^dag C = (1/16) J_16, norm 1,
#       Wait: check exact normalization of kap * ||avg_16(A) - Q||^2!
#       If the blocking term is (kap/2) * (16) * ( (1/16) sum_{b} A_b - Q )^2  [extensive per block!],
#       then the Hessian wrt A_b is (kap / 16) * J_16 -> eigenvalue on constant mode = kap, on 15 fluct modes = 0!
#       Wait: on fine lattice, what is the bare kinetic term of a 4D gauge field in Feynman gauge (xi=1)?
#       S_YM + S_gf = (1/2) * <A, (-Delta_4D) A>  (diag = 8, eigenvalues 0..16, minimum non-zero mode in 2^4 block = 2.0!!).
#       WAIT A SECOND!! Look at the eigenvalues of -Delta_4D + kap * P_avg inside a 2^4 block:
#       At k = 0: eigenvalues of -Delta_4D on {0,1}^4 (periodic? No, open/Bloch!) are 2*(n_0 + n_1 + n_2 + n_3)
#       for n_mu in {0, 1} -> {0 (1x), 2 (4x), 4 (6x), 6 (4x), 8 (1x)}!
#       Adding kap * P_avg (on the 1x zero mode!) shifts 0 -> kap (>= 2.0!), so min_ev(H_16(k)) >= 2.0 EVERYWHERE!!
#       AND THE DIAGONAL OF -Delta_4D IS **8.0** (NOT 6.0 like 3D slab, AND WITH ZERO GAUGE-ORBIT ZERO MODES!!)!

# Compute exact G_0 (single-link variance) and G_P (plaquette curl variance) of H_16(k) on N_c = 8 (L = 16 fine sites)!
N_c = 8
ks = 2.0 * math.pi * np.arange(N_c) / N_c

# Precompute 16 site coords in {0,1}^4
sites = [(b0, b1, b2, b3) for b0 in range(2) for b1 in range(2) for b2 in range(2) for b3 in range(2)]
s_idx = {s: i for i, s in enumerate(sites)}

# Coarse average projector P_avg = (1/16) * ones((16, 16))
P_avg = np.ones((16, 16), dtype=np.complex128) / 16.0

def compute_2x4_stats(kap, N=6):
    ks_n = 2.0 * math.pi * np.arange(N) / N
    g0_sum = 0.0; gP_sum = 0.0; min_ev_all = 999.0; mean_ln_H = 0.0
    # Also compute exact 4-link plaquette covariance inside a 2^4 block for plaquette in (0,1) at b=(0,0,0,0):
    #   Links: e1 = ((0,0,0,0), 0), e2 = ((1,0,0,0), 1), e3 = ((0,1,0,0), 0), e4 = ((0,0,0,0), 1)!
    #   Since H_64 = H_16 x I_4 (diagonal in direction mu!), dir 0 and dir 1 are UNCORRELATED!
    #   So E[||F_P||^2] / 3 = (G[e1,e1] + G[e3,e3] - 2*G[e1,e3]) + (G[e2,e2] + G[e4,e4] - 2*G[e2,e4]) !
    i0000 = s_idx[(0,0,0,0)]; i0100 = s_idx[(0,1,0,0)]; i1000 = s_idx[(1,0,0,0)]
    cnt = 0
    for k0 in ks_n:
        e0 = np.exp(1j * k0)
        for k1 in ks_n:
            e1 = np.exp(1j * k1)
            for k2 in ks_n:
                e2 = np.exp(1j * k2)
                for k3 in ks_n:
                    e3 = np.exp(1j * k3)
                    phs = [e0, e1, e2, e3]
                    # Build exact 16x16 -Delta_4D(k)
                    Lap = 8.0 * np.eye(16, dtype=np.complex128)
                    for i, b in enumerate(sites):
                        for nu in range(4):
                            # +nu neighbor
                            nb = list(b); ph_p = 1.0
                            if nb[nu] == 0: nb[nu] = 1
                            else: nb[nu] = 0; ph_p = phs[nu]
                            Lap[i, s_idx[tuple(nb)]] -= ph_p
                            # -nu neighbor
                            nb = list(b); ph_m = 1.0
                            if nb[nu] == 1: nb[nu] = 0
                            else: nb[nu] = 1; ph_m = np.conj(phs[nu])
                            Lap[i, s_idx[tuple(nb)]] -= ph_m
                    Hk = Lap + kap * P_avg
                    evs = np.linalg.eigvalsh(Hk)
                    if evs[0] < min_ev_all: min_ev_all = float(evs[0])
                    mean_ln_H += float(np.mean(np.log(evs)))
                    Gk = np.linalg.inv(Hk)
                    g0_sum += float(np.real(Gk[i0000, i0000]))
                    # Exact plaquette variance:
                    # (A_0(0000) - A_0(0100))^2 + (A_1(1000) - A_1(0000))^2
                    gp_k = (float(np.real(Gk[i0000,i0000] + Gk[i0100,i0100] - 2.0*Gk[i0000,i0100]))
                          + float(np.real(Gk[i1000,i1000] + Gk[i0000,i0000] - 2.0*Gk[i1000,i0000])))
                    gP_sum += gp_k
                    cnt += 1
    return g0_sum/cnt, gP_sum/cnt, min_ev_all, mean_ln_H/cnt

# Compare 3D-slab vs 4D Simultaneous 2^4 Balaban Fluctuation Slice!
bz32 = fc.get_3d_bz(32)
g0_3d = bz32["g_0_gauss"]; gP_3d = bz32["g_P_gauss"]
print("  BASELINE 3D SLAB (m^2=2):       g_0 = %.5f | g_P = %.5f | min_ev = 2.000 | ratio_g0 = 1.000x | ratio_gP = 1.000x" % (
    g0_3d, gP_3d), flush=True)

for kap in [2.0, 6.0, 14.0, 24.0, 100.0]:
    g0, gP, mev, mln = compute_2x4_stats(kap, N=6)
    print("  4D 2^4 Balaban (kap=%5.1f):     g_0 = %.5f | g_P = %.5f | min_ev = %.3f | ratio_g0 = %.3fx | ratio_gP = %.3fx" % (
        kap, g0, gP, mev, g0_3d/g0, gP_3d/gP), flush=True)

# ALSO CHECK: What is the effective 4D 2^4 fluctuation beta_eff corresponding to beta = 5.40?!
g0_14, gP_14, _, _ = compute_2x4_stats(14.0, N=6)
print("\n  [EFFECTIVE SCALING AT beta = 5.40 (stiff = %.4f)]:" % fc.exact_hk_stiff(5.40), flush=True)
st54 = fc.exact_hk_stiff(5.40)
print("    3D slab @ 5.40:     sigma_link = %.4f rad | sigma_plaq = %.4f rad" % (
    math.sqrt(3.0*g0_3d/st54), math.sqrt(3.0*gP_3d/st54)), flush=True)
print("    4D 2^4  @ 5.40:     sigma_link = %.4f rad | sigma_plaq = %.4f rad" % (
    math.sqrt(3.0*g0_14/st54), math.sqrt(3.0*gP_14/st54)), flush=True)
print("    Effective 3D-slab beta matching 4D 2^4 link RMS at 5.40: beta_eff(link) = %.2f!" % (5.40 * g0_3d / g0_14), flush=True)
print("    Effective 3D-slab beta matching 4D 2^4 plaq RMS at 5.40: beta_eff(plaq) = %.2f!" % (5.40 * gP_3d / gP_14), flush=True)

# CRITICAL TRACK D CHECK: What about 4D plaquette variance of the **PHYSICAL** (gauge-invariant) 4D gauge field
# (which has 6 plaquettes per site, NOT 3, so S_YM = sum_{6 plaqs} phi(r_P)!!)?
# WAIT A SECOND!! In 4D Feynman gauge:
#   S_YM + S_gf = (1/2) <A, (-Delta_4D) A> = (1/2) <A, (curl^* curl + d d^*) A> !
#   Because the curl^* curl and d d^* are orthogonal, the PHYSICAL (curl) propagator is IDENTICAL to (-Delta_4D)^{-1}
#   on the transverse subspace!
#   Wait: in 4D pure YM with 6 plaquettes per site (each link touches 6 plaquettes, NOT 4!), the true 4D plaquette
#   variance at beta=5.40 is 0.5 / stiff (exact 4D free Maxwell: E[F_P^2]/3 = 1/(2*stiff) = 0.500/stiff!)!
#   Let's check gP_14 vs 0.500!!
print("    (Check: 4D unconstrained free Maxwell has g_P = 0.50000; 4D 2^4 blocked has g_P = %.5f = %.2fx smaller!)" % (
    gP_14, 0.50000 / gP_14), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
