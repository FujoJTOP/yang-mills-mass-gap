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
print("p2_r1002 (Wave 17, Track A26): 3D MASSIVE SLAB b=2 BLOCK-COARSENING RG (MASS/PLAQ x4 PER STEP!)", flush=True)
print("========================================================================================================", flush=True)

# Exact 3D massive slab H_0 = 2*I + curl^* curl on T_L^3, blocked into 2^3 cubes (8 fine sites = 24 fine links -> 3 coarse links)!
# Compute:
#   (1) Exact Schur complement H_coarse(k) of the coarse 3D field Q_{y, mu} = (1/4) sum_{transverse 4} (A_{2y,mu} + A_{2y+e_mu,mu})
#       (Wait: standard lattice 2-step line average along mu, averaged over the 4 transverse positions in 2^3 cube!)
#   (2) Exact coarse 1-link Dobrushin L1 row-sum of H_coarse (check if 1 step ALREADY makes coarse 3D slab Dobrushin < 1!!)!
#   (3) Exact fluctuation propagator G_fluct = (H_0 + kap * C^dag C)^{-1}: check g_0^{fluct}, g_P^{fluct}, min_ev, ||G||_1!

sites = [(b0, b1, b2) for b0 in range(2) for b1 in range(2) for b2 in range(2)]
s_idx = {s: i for i, s in enumerate(sites)}

def lid24(b, mu): return s_idx[b] * 3 + mu

# Coarse blocking matrix C: shape (3, 24), C[mu, lid24(b, nu)] = (1/4) * delta_{mu, nu}
# (Wait: sum of 2 links along mu = line integral, averaged over 4 transverse copies -> factor 1/4 so
#  a constant field A_mu = c gives Q_mu = 2*c, matching coarse lattice spacing a' = 2a!)
C_blk = np.zeros((3, 24), dtype=np.complex128)
for b in sites:
    for mu in range(3):
        C_blk[mu, lid24(b, mu)] = 0.25 # sum over 8 links * 0.25 = 2.0 * avg_A!

def build_H24(k0, k1, k2):
    phs = [np.exp(1j*k0), np.exp(1j*k1), np.exp(1j*k2)]
    H = 2.0 * np.eye(24, dtype=np.complex128)
    # 3 plaquette orientations per site b in {0,1}^3: (0,1), (0,2), (1,2)
    for b in sites:
        for m1, m2 in [(0,1), (0,2), (1,2)]:
            # Plaquette at b in (m1, m2): e1=(b, m1), e2=(b+m1, m2), -e3=(b+m2, m1), -e4=(b, m2)
            def shift(bb, d):
                nb = list(bb); ph = 1.0
                if nb[d] == 0: nb[d] = 1
                else: nb[d] = 0; ph = phs[d]
                return tuple(nb), ph
            b_m1, ph1 = shift(b, m1)
            b_m2, ph2 = shift(b, m2)
            v = np.zeros(24, dtype=np.complex128)
            v[lid24(b, m1)]    += 1.0
            v[lid24(b_m1, m2)] += ph1
            v[lid24(b_m2, m1)] -= ph2
            v[lid24(b, m2)]    -= 1.0
            H += np.outer(np.conj(v), v)
    return H

# Compute exact coarse effective Hessian H_coarse(k) = (C H^{-1} C^dag)^{-1} (exact hard-blocking Schur complement!)
# AND exact soft-Gaussian (kap) fluctuation stats!
N_c = 8
ks = 2.0 * math.pi * np.arange(N_c) / N_c

H_c_k = np.zeros((N_c, N_c, N_c, 3, 3), dtype=np.complex128)
for ix, k0 in enumerate(ks):
    for iy, k1 in enumerate(ks):
        for iz, k2 in enumerate(ks):
            H24 = build_H24(k0, k1, k2)
            G24 = np.linalg.inv(H24)
            G_c = C_blk @ G24 @ C_blk.conj().T
            H_c_k[ix, iy, iz] = np.linalg.inv(G_c)

# Transform H_c_k to real space to inspect EXACT coarse 1-link Dobrushin constant!
H_c_x = np.real(np.fft.ifftn(H_c_k, axes=(0, 1, 2)))
diag_c = H_c_x[0, 0, 0, 0, 0]
off_l1_c = float(np.sum(np.abs(H_c_x[:, :, :, 0, :]))) - abs(diag_c)
dob_1step = off_l1_c / abs(diag_c)
print("  [1A] EXACT 1-STEP b=2 HARD-BLOCKED COARSE 3D SLAB H_coarse (N_c=%d):" % N_c, flush=True)
print("       diag(H_c) = %.5f | sum_{off}|H_c| = %.5f | 1-LINK DOBRUSHIN = %.5f  %s" % (
    diag_c, off_l1_c, dob_1step, ">>> CONTRACTIVE (< 1) IN 1 SINGLE STEP!! <<<" if dob_1step < 1.0 else "(needs 2 steps)"), flush=True)
print("       Exact coarse mass at k=0: H_c(0)[0,0] = %.5f (exact 4.00000!) | H_c(pi,pi,pi) evs = %s" % (
    float(np.real(H_c_k[0,0,0,0,0])), np.round(np.linalg.eigvalsh(H_c_k[N_c//2, N_c//2, N_c//2]), 4)), flush=True)

# Check 2-step b=4 coarse 3D slab Dobrushin too (iterate on H_c_k!)
# And check FLUCTUATION slice (H_24 + kap * C^dag C)^{-1} for kap = 4, 16, 64, 1000!
bz32 = fc.get_3d_bz(32)
g0_3d = bz32["g_0_gauss"]; gP_3d = bz32["g_P_gauss"]
print("\n  [1B] EXACT 3D-SLAB b=2 FLUCTUATION SLICE G_fluct = (2*I + curl^* curl + kap * C^dag C)^{-1}:", flush=True)
print("       BASELINE 3D SLAB (kap=0):    g_0 = %.5f | g_P = %.5f | min_ev = 2.000" % (g0_3d, gP_3d), flush=True)

# Also test: what if we constrain ALL 3 coarse links + ALSO constrain the 12 face-averages (or 3D axial tree)?
for kap in [2.0, 8.0, 32.0, 200.0]:
    g0_s = 0.0; gP_s = 0.0; mev = 999.0; cnt = 0
    CC = C_blk.conj().T @ C_blk
    for ix, k0 in enumerate(ks):
        for iy, k1 in enumerate(ks):
            for iz, k2 in enumerate(ks):
                Hk = build_H24(k0, k1, k2) + kap * CC
                ev0 = float(np.linalg.eigvalsh(Hk)[0])
                if ev0 < mev: mev = ev0
                Gk = np.linalg.inv(Hk)
                g0_s += float(np.real(Gk[0, 0]))
                # Plaquette (0,0,0) xy: e1=(000,0), e2=(100,1), -e3=(010,0), -e4=(000,1)
                vP = np.zeros(24); vP[lid24((0,0,0),0)]=1.; vP[lid24((1,0,0),1)]=1.; vP[lid24((0,1,0),0)]=-1.; vP[lid24((0,0,0),1)]=-1.
                gP_s += float(np.real(vP @ Gk @ vP))
                cnt += 1
    g0_f = g0_s / cnt; gP_f = gP_s / cnt
    print("       3D b=2 fluct (kap=%5.1f):   g_0 = %.5f (%.2fx) | g_P = %.5f (%.2fx) | min_ev = %.3f" % (
        kap, g0_f, g0_3d/g0_f, gP_f, gP_3d/gP_f, mev), flush=True)

# WAIT A SECOND!! CHECK ONE MORE THING:
# What if in 3D we block by **2-STEP 1D DECIMATION ALONG ONE AXIS** (integrate out odd z-planes FIRST,
# keeping even z-planes FIXED)?!
# CHECK: If ALL links on even z-planes (z = 2k) are FIXED, what is the conditional system on the odd z-planes (z = 2k+1)?
#   - Every odd z-plane is a **COMPLETELY INDEPENDENT 2D `xy`-PLANE**!!
#   - Every `z`-link connecting z=2k to z=2k+1 is **INDEPENDENT** between z-slabs [2k, 2k+2]!!
#   - Inside a single slab z in [0, 2] (with z=0 and z=2 FIXED!), we have ONLY ONE 2D `xy`-plane (at z=1) + TWO layers of z-links!
#   - AND WE ALREADY KNOW HOW TO CLOSE A 2D PLANE AT beta = 5.10 < 5.40 (FCRT-127h [T]!!)!
#   CHECK THE EXACT GAUSSIAN STATS OF THIS **2-LAYER z-SLAB (z=0, 2 FIXED; z=1 + z-links INTEGRATED OUT)**!!
print("\n  [1C] EXACT 2-LAYER z-SLAB (z=0 & z=2 xy-links FIXED -> INTEGRATE OUT z=1 xy-links & z-links!):", flush=True)
# At fixed z=0 and z=2 xy-links: variables per (x,y) site are:
#   0: x-link at z=1 (2*phi + 2 xz-plaqs + 2 xy-plaqs)
#   1: y-link at z=1 (2*phi + 2 yz-plaqs + 2 xy-plaqs)
#   2: z-link at z=0->1 (2*phi + 4 xz/yz-plaqs)
#   3: z-link at z=1->2 (2*phi + 4 xz/yz-plaqs)
# Notice: the slabs [0,2], [2,4], ... are **100% CONDITIONALLY INDEPENDENT 2D SYSTEMS**!
# Compute exact 4x4 2D-BZ Hessian H_slab(kx, ky) of the conditional slab AND its Schur complement on the fixed even z-planes!
N2 = 32; ks2 = 2.0 * math.pi * np.arange(N2) / N2
g0_xy1 = 0.0; g0_z = 0.0; gP_xy1 = 0.0; gP_xz = 0.0; mev_2d = 999.0
for kx in ks2:
    dx = 1.0 - np.exp(1j*kx)
    for ky in ks2:
        dy = 1.0 - np.exp(1j*ky)
        # 4 vars: [x1, y1, z0, z1]
        H4 = 2.0 * np.eye(4, dtype=np.complex128)
        # xy-plaq at z=1: dx*y1 - dy*x1
        v_xy = np.array([-dy, dx, 0.0, 0.0])
        H4 += np.outer(np.conj(v_xy), v_xy)
        # xz-plaq (z=0->1): (x0=0) + z0(x+1) - x1 - z0(x) = -x1 - dx*z0
        v_xz0 = np.array([-1.0, 0.0, -dx, 0.0])
        H4 += np.outer(np.conj(v_xz0), v_xz0)
        # xz-plaq (z=1->2): x1 + z1(x+1) - (x2=0) - z1(x) = x1 - dx*z1
        v_xz1 = np.array([1.0, 0.0, 0.0, -dx])
        H4 += np.outer(np.conj(v_xz1), v_xz1)
        # yz-plaq (z=0->1): -y1 - dy*z0
        v_yz0 = np.array([0.0, -1.0, -dy, 0.0])
        H4 += np.outer(np.conj(v_yz0), v_yz0)
        # yz-plaq (z=1->2): y1 - dy*z1
        v_yz1 = np.array([0.0, 1.0, 0.0, -dy])
        H4 += np.outer(np.conj(v_yz1), v_yz1)
        ev0 = float(np.linalg.eigvalsh(H4)[0])
        if ev0 < mev_2d: mev_2d = ev0
        G4 = np.linalg.inv(H4)
        g0_xy1 += float(np.real(G4[0, 0]))
        g0_z   += float(np.real(G4[2, 2]))
        gP_xy1 += float(np.real(np.conj(v_xy) @ G4 @ v_xy))
        gP_xz  += float(np.real(np.conj(v_xz0) @ G4 @ v_xz0))
N2sq = N2 * N2
print("       Conditional 2D slab (z=0,2 fixed): min_ev=%.3f | g0_xy1=%.5f (%.2fx) | g0_z=%.5f | gP_xy1=%.5f (%.2fx) | gP_xz=%.5f" % (
    mev_2d, g0_xy1/N2sq, g0_3d/(g0_xy1/N2sq), g0_z/N2sq, gP_xy1/N2sq, gP_3d/(gP_xy1/N2sq), gP_xz/N2sq), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
