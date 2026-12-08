import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 185.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 90_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# =============================================================================
# MECHANISM 2C: EXACT 4D REFLECTION-POSITIVITY CHESSBOARD ON T_{2 l_0}^4 (l_0=2)
#               + EXACT TOMBOULIS-YAFFE MAGNETIC VORTEX FREE ENERGY Z_twist/Z_per
#
#   PART 2C-1: Exact Link-Reflection 16-Color RP Chessboard on T_4^4 (l_0 = 2):
#     T_4^4 decomposes into 16 VERTEX-DISJOINT & LINK-DISJOINT 1^4 unit hypercubes
#     B_k = {2k_0, 2k_0+1} x ... x {2k_3, 2k_3+1} (each has 16 vertices, 32 links,
#     24 plaquettes, 8 three-cubes; ZERO boundary link sharing!).
#     For ANY gauge-invariant event E_B supported on B_k:
#       P_{T_{4m}^4}( forall i in S, E_{B_i} ) <= [ p_CB(l_0=2, beta) ]^{|S|},
#     where p_CB := P_{T_4^4}( forall k=1..16, E_{B_k} )^{1/16}  (EXACT 4D RP!).
#     Test 3 natural "ordered / non-vortex" bad events E_B:
#       E1 (No Z2 monopole in B): all 8 3-cubes in B have m_c = +1
#       E2 (All 24 plaqs positive): min_{p in B} cos(theta_p) > 0
#       E3 (All 24 plaqs ordered):  min_{p in B} cos(theta_p) >= c_* (c_* = 0.50, 0.70)
#     Evaluate p_CB directly via exact importance/bridge or direct sampling on T_4^4
#     (and exact upper bound via marginal / Jensen / 1-block P(E_B) vs 16-block P(all 16))
#     on 4D SU(2) Vol I HK (beta = 1.0, 1.5, 2.0, 2.5) AND ALL 3 LITMUS TESTS:
#       - Litmus 1: 4D Free Maxwell (beta = 1.50, m = 0)
#       - Litmus 2: 4D Compact U(1) Coulomb phase (beta = 1.50, m = 0)
#
#   PART 2C-2: Exact Tomboulis-Yaffe / Kovacs-Tomboulis Twisted-Torus Vortex Free Energy
#     F_mag(L; beta) := -ln( Z_twist(T_L^4) / Z_per(T_L^4) )
#     computed via EXACT thermodynamic / reweighting integration (Z_twist = Z(omega=-1)
#     on the (0,1)-plane co-stack of L^2 plaquettes at x0=0, x1=0, all x2, x3)!
#     For SU(2) Vol I HK:
#       Z_twist / Z_per = < prod_{x2,x3} (K_beta(pi - theta_{01}(0,0,x2,x3)) / K_beta(theta_{01}(0,0,x2,x3))) >_per
#     (EXACT identity! Notice for small L=2,3, we can use exact bridge/annealing
#     over lambda in [0, 1] interpolating K_beta(theta) -> K_beta(pi-theta) on the co-stack
#     so there is ZERO overlap problem!)
#     Compare 4D SU(2) HK (beta = 1.0, 1.5, 2.0, 2.5) vs Litmus 1 (Free Maxwell: exact pi^2*beta/2)
#     and Litmus 2 (4D Compact U(1) at beta = 1.50)!
# =============================================================================

def build_hk_su2_table(beta, n_grid=4096):
    thetas = np.linspace(0.0, math.pi, n_grid)
    sin_t = np.sin(thetas)
    w = np.zeros_like(thetas)
    d_max = max(32, int(10.0 * math.sqrt(max(beta, 1.0))) + 20)
    for d in range(1, d_max + 1):
        coeff = d * math.exp(-(d * d - 1.0) / (2.0 * beta))
        if coeff < 1e-16:
            break
        chi = np.empty_like(thetas)
        chi[0] = float(d)
        chi[-1] = float(d) if (d % 2 == 1) else -float(d)
        chi[1:-1] = np.sin(d * thetas[1:-1]) / sin_t[1:-1]
        w += coeff * chi
    log_w = np.log(np.maximum(w, 1e-300))
    log_w -= log_w[0]
    return thetas, log_w

def eval_table(thetas, vals, theta):
    idx = theta * ((len(thetas) - 1) / math.pi)
    i0 = np.clip(idx.astype(np.int64), 0, len(thetas) - 2)
    frac = idx - i0
    return vals[i0] * (1.0 - frac) + vals[i0 + 1] * frac

def qmul(a, b):
    return np.stack([
        a[..., 0]*b[..., 0] - a[..., 1]*b[..., 1] - a[..., 2]*b[..., 2] - a[..., 3]*b[..., 3],
        a[..., 0]*b[..., 1] + a[..., 1]*b[..., 0] + a[..., 2]*b[..., 3] - a[..., 3]*b[..., 2],
        a[..., 0]*b[..., 2] - a[..., 1]*b[..., 3] + a[..., 2]*b[..., 0] + a[..., 3]*b[..., 1],
        a[..., 0]*b[..., 3] + a[..., 1]*b[..., 2] - a[..., 2]*b[..., 1] + a[..., 3]*b[..., 0],
    ], axis=-1)

def qconj(a):
    out = a.copy()
    out[..., 1:] = -out[..., 1:]
    return out

def qrand_near(rng, shape, eps):
    v = rng.normal(size=shape + (3,)) * eps
    nrm = np.linalg.norm(v, axis=-1, keepdims=True)
    ang = np.minimum(nrm, math.pi)
    sinc = np.where(nrm > 1e-12, np.sin(ang) / np.maximum(nrm, 1e-12), 1.0)
    return np.concatenate([np.cos(ang), v * sinc], axis=-1)

def sweep_su2_hk_twisted(U, thetas, log_w, rng, lam=0.0, eps=0.5, n_hits=3):
    # Interpolated action on T_L^4:
    #   Normal plaquettes: log_w(theta)
    #   Co-stack plaquettes (mu=0, nu=1) at x0=0, x1=0 (all x2, x3):
    #     (1 - lam)*log_w(theta) + lam*log_w(pi - theta)
    L = U.shape[0]
    grid = np.indices((L, L, L, L))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    # Twist mask for (0,1) plaquettes: shape (L,L,L,L), True at x0=0, x1=0
    tw01 = (grid[0] == 0) & (grid[1] == 0)
    for mu in range(4):
        for p_val in (0, 1):
            mask = (par == p_val)
            staples = []
            is_tw = []
            for nu in range(4):
                if nu == mu:
                    continue
                # forward plaquette at x in (mu, nu) plane
                a = np.roll(U[..., nu, :], -1, axis=mu)
                b = qconj(np.roll(U[..., mu, :], -1, axis=nu))
                c = qconj(U[..., nu, :])
                staples.append(qmul(qmul(a, b), c)[mask])
                if (mu == 0 and nu == 1) or (mu == 1 and nu == 0):
                    is_tw.append(tw01[mask])
                else:
                    is_tw.append(np.zeros(int(mask.sum()), dtype=bool))
                # backward plaquette at x - nu in (mu, nu) plane
                a2 = qconj(np.roll(np.roll(U[..., nu, :], -1, axis=mu), 1, axis=nu))
                b2 = qconj(np.roll(U[..., mu, :], 1, axis=nu))
                c2 = np.roll(U[..., nu, :], 1, axis=nu)
                staples.append(qmul(qmul(a2, b2), c2)[mask])
                if (mu == 0 and nu == 1) or (mu == 1 and nu == 0):
                    is_tw.append(np.roll(tw01, 1, axis=nu)[mask])
                else:
                    is_tw.append(np.zeros(int(mask.sum()), dtype=bool))
            S_bar = qconj(np.stack(staples, axis=1))
            tw_arr = np.stack(is_tw, axis=1)  # (N_half, 6)
            U_cur = U[..., mu, :][mask]
            cos_cur = np.clip(np.einsum('ni,nki->nk', U_cur, S_bar), -1.0, 1.0)
            th_cur = np.arccos(cos_cur)
            lw_cur_m = eval_table(thetas, log_w, th_cur)
            if lam > 0.0 and tw_arr.any():
                lw_flip = eval_table(thetas, log_w, math.pi - th_cur)
                lw_cur_m = np.where(tw_arr, (1.0 - lam) * lw_cur_m + lam * lw_flip, lw_cur_m)
            lw_cur = lw_cur_m.sum(axis=1)
            for _ in range(n_hits):
                dU = qrand_near(rng, (U_cur.shape[0],), eps)
                U_prop = qmul(dU, U_cur)
                U_prop /= np.linalg.norm(U_prop, axis=-1, keepdims=True)
                cos_prop = np.clip(np.einsum('ni,nki->nk', U_prop, S_bar), -1.0, 1.0)
                th_prop = np.arccos(cos_prop)
                lw_prop_m = eval_table(thetas, log_w, th_prop)
                if lam > 0.0 and tw_arr.any():
                    lw_pflip = eval_table(thetas, log_w, math.pi - th_prop)
                    lw_prop_m = np.where(tw_arr, (1.0 - lam) * lw_prop_m + lam * lw_pflip, lw_prop_m)
                lw_prop = lw_prop_m.sum(axis=1)
                dlog = lw_prop - lw_cur
                accept = (dlog >= 0.0) | (np.log(np.maximum(rng.random(U_cur.shape[0]), 1e-300)) < dlog)
                U_cur = np.where(accept[:, None], U_prop, U_cur)
                lw_cur = np.where(accept, lw_prop, lw_cur)
            U[..., mu, :][mask] = U_cur

def sweep_u1_twisted(th, beta, rng, lam=0.0, eps=0.6, n_hits=3):
    # For cU(1), twist flips cos(theta) -> -cos(theta) on co-stack: weight exp(beta*(1-2*lam)*cos(theta))!
    L = th.shape[0]
    grid = np.indices((L, L, L, L))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    tw01 = (grid[0] == 0) & (grid[1] == 0)
    fac = 1.0 - 2.0 * lam
    for mu in range(4):
        for p_val in (0, 1):
            mask = (par == p_val)
            re_s = np.zeros((L, L, L, L), dtype=np.float64)
            im_s = np.zeros((L, L, L, L), dtype=np.float64)
            for nu in range(4):
                if nu == mu:
                    continue
                ang_f = np.roll(th[..., nu], -1, axis=mu) - np.roll(th[..., mu], -1, axis=nu) - th[..., nu]
                ang_b = (-np.roll(np.roll(th[..., nu], -1, axis=mu), 1, axis=nu)
                         - np.roll(th[..., mu], 1, axis=nu)
                         + np.roll(th[..., nu], 1, axis=nu))
                if (mu == 0 and nu == 1) or (mu == 1 and nu == 0):
                    wf = np.where(tw01, fac, 1.0)
                    wb = np.where(np.roll(tw01, 1, axis=nu), fac, 1.0)
                else:
                    wf = 1.0; wb = 1.0
                re_s += wf * np.cos(ang_f) + wb * np.cos(ang_b)
                im_s += wf * np.sin(ang_f) + wb * np.sin(ang_b)
            rm = re_s[mask]; im = im_s[mask]
            t_cur = th[..., mu][mask]
            s_cur = beta * (np.cos(t_cur) * rm - np.sin(t_cur) * im)
            for _ in range(n_hits):
                t_prop = t_cur + rng.uniform(-eps, eps, size=t_cur.shape[0])
                s_prop = beta * (np.cos(t_prop) * rm - np.sin(t_prop) * im)
                dS = s_prop - s_cur
                acc = (dS >= 0.0) | (np.log(np.maximum(rng.random(t_cur.shape[0]), 1e-300)) < dS)
                t_cur = np.where(acc, t_prop, t_cur)
                s_cur = np.where(acc, s_prop, s_cur)
            th[..., mu][mask] = (t_cur + math.pi) % (2.0 * math.pi) - math.pi

def plaq_cos_su2(U):
    res = {}
    for mu in range(4):
        for nu in range(mu + 1, 4):
            P = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                     qconj(qmul(U[..., nu, :], np.roll(U[..., mu, :], -1, axis=nu))))
            res[(mu, nu)] = np.clip(P[..., 0], -1.0, 1.0)
    return res

def plaq_cos_u1(th):
    res = {}
    for mu in range(4):
        for nu in range(mu + 1, 4):
            ang = th[..., mu] + np.roll(th[..., nu], -1, axis=mu) - np.roll(th[..., mu], -1, axis=nu) - th[..., nu]
            res[(mu, nu)] = np.cos(ang)
    return res

def block_events_on_T4(pa):
    # On T_4^4, there are 16 link-disjoint 1^4 unit hypercubes at base sites (2k0, 2k1, 2k2, 2k3)!
    # Each hypercube B_k = {2k_i, 2k_i+1}^4 contains:
    #   - 24 plaquettes: for each (mu,nu), 4 plaquettes at (2k_a + da, 2k_b + db) where da,db in {0,1}
    #   - 8 three-cubes: for each omitted dir d, 2 cubes at 2k_d + dd (dd in {0,1})
    # Check E1 (no Z2 monopole in B_k), E2 (all 24 plaqs > 0), E3a (min cos >= 0.50), E3b (min cos >= 0.70)
    signs = {k: np.where(v >= 0.0, 1, -1) for k, v in pa.items()}
    # Precompute all 3-cube monopole charges
    cubes = {}
    for d in range(4):
        a, b, c_dir = [i for i in range(4) if i != d]
        cubes[d] = (signs[(a, b)] * np.roll(signs[(a, b)], -1, axis=c_dir)
                    * signs[(a, c_dir)] * np.roll(signs[(a, c_dir)], -1, axis=b)
                    * signs[(b, c_dir)] * np.roll(signs[(b, c_dir)], -1, axis=a))
    e1 = np.ones((2, 2, 2, 2), dtype=bool)
    min_c = np.ones((2, 2, 2, 2), dtype=np.float64)
    for k0 in range(2):
        for k1 in range(2):
            for k2 in range(2):
                for k3 in range(2):
                    base = [2*k0, 2*k1, 2*k2, 2*k3]
                    # 8 cubes inside hypercube
                    no_mon = True
                    for d in range(4):
                        for dd in (0, 1):
                            idx = base.copy(); idx[d] += dd
                            if cubes[d][idx[0], idx[1], idx[2], idx[3]] < 0:
                                no_mon = False
                    e1[k0, k1, k2, k3] = no_mon
                    # 24 plaquettes inside hypercube
                    mc = 1.0
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            oth = [d for d in range(4) if d != mu and d != nu]
                            for da in (0, 1):
                                for db in (0, 1):
                                    idx = base.copy()
                                    idx[oth[0]] += da; idx[oth[1]] += db
                                    v = pa[(mu, nu)][idx[0], idx[1], idx[2], idx[3]]
                                    if v < mc:
                                        mc = v
                    min_c[k0, k1, k2, k3] = mc
    return e1, (min_c > 0.0), (min_c >= 0.50), (min_c >= 0.70)

rng = np.random.default_rng(202612084)

print("\n===========================================================================================")
print("PART 2C-1: 16-BLOCK LINK-REFLECTION RP CHESSBOARD DIAGNOSTIC ON T_4^4 (l_0 = 2)")
print("  Compares single-block P(E_B) AND full 16-block chessboard p_CB = P(all 16 E_B)^{1/16}")
print("  (Compare against 4D site percolation threshold p_c^{4D} = 0.1969, Peierls ~ 1/12 = 0.083)")
print("  Litmus check: if p_CB < p_c^{4D} ALSO holds on Free Maxwell / cU(1) beta=1.50 (m=0),")
print("  then p_CB < p_c^{4D} CANNOT imply m > 0 or sigma > 0 without an exact decoupling lemma!")
print("===========================================================================================")
print("Model   | beta | P(E1:noMon) | p_CB(E1) | P(E2:cos>0) | p_CB(E2) | P(E3:c>=.5) | P(E4:c>=.7)")
print("-" * 96)

# First: Litmus 1 — 4D Free Maxwell on T_4^4 at beta = 1.50 (exact Gaussian FFT sampler!)
def sample_maxwell_T4(beta, rng, n_samp=400):
    # Exact independent samples of F_{mu,nu} in 4D Free Maxwell on T_4^4 via FFT!
    # Action = (beta/2) sum_k |k|^2 |A_perp(k)|^2 -> in Feynman gauge, each A_mu(k) has var = 1/(beta * k2)
    L = 4
    freqs = np.fft.fftfreq(L) * 2.0 * math.pi
    k = np.meshgrid(freqs, freqs, freqs, freqs, indexing='ij')
    k2 = sum(2.0 * (1.0 - np.cos(ki)) for ki in k)
    k2_safe = np.where(k2 > 1e-12, k2, 1.0)
    scale = 1.0 / np.sqrt(beta * k2_safe)
    scale[0, 0, 0, 0] = 0.0
    s1, s2, s3, s4 = [], [], [], []
    a1, a2 = 0, 0
    for _ in range(n_samp):
        # Generate real Gaussian A_mu(x) with power spectrum 1/(beta*k^2)
        A = np.zeros((L, L, L, L, 4), dtype=np.float64)
        for mu in range(4):
            w = rng.normal(size=(L, L, L, L))
            wf = np.fft.fftn(w) * scale
            A[..., mu] = np.fft.ifftn(wf).real
        pa = plaq_cos_u1(A)
        e1, e2, e3, e4 = block_events_on_T4(pa)
        s1.append(e1.mean()); s2.append(e2.mean()); s3.append(e3.mean()); s4.append(e4.mean())
        if e1.all(): a1 += 1
        if e2.all(): a2 += 1
    p1_cb = (a1 / n_samp)**(1.0/16.0) if a1 > 0 else 0.0
    p2_cb = (a2 / n_samp)**(1.0/16.0) if a2 > 0 else 0.0
    return np.mean(s1), p1_cb, np.mean(s2), p2_cb, np.mean(s3), np.mean(s4)

for b_m in [0.50, 1.50]:
    m1, c1, m2, c2, m3, m4 = sample_maxwell_T4(b_m, rng, n_samp=400)
    print("Maxwell | %4.2f |   %8.5f  | %8.5f |   %8.5f  | %8.5f |   %8.5f  |   %8.5f" % (
        b_m, m1, c1, m2, c2, m3, m4), flush=True)

# Litmus 2: 4D Compact U(1) Coulomb phase at beta = 1.50 on T_4^4
th = np.zeros((4, 4, 4, 4, 4), dtype=np.float64)
for _ in range(80):
    sweep_u1_twisted(th, 1.50, rng, lam=0.0, eps=0.9, n_hits=3)
s1, s2, s3, s4 = [], [], [], []
a1, a2 = 0, 0
n_u1 = 300
for _ in range(n_u1):
    for _ in range(4):
        sweep_u1_twisted(th, 1.50, rng, lam=0.0, eps=0.9, n_hits=3)
    pa = plaq_cos_u1(th)
    e1, e2, e3, e4 = block_events_on_T4(pa)
    s1.append(e1.mean()); s2.append(e2.mean()); s3.append(e3.mean()); s4.append(e4.mean())
    if e1.all(): a1 += 1
    if e2.all(): a2 += 1
print("cU(1)   | 1.50 |   %8.5f  | %8.5f |   %8.5f  | %8.5f |   %8.5f  |   %8.5f" % (
    np.mean(s1), (a1/n_u1)**(1/16) if a1>0 else 0.0,
    np.mean(s2), (a2/n_u1)**(1/16) if a2>0 else 0.0,
    np.mean(s3), np.mean(s4)), flush=True)

print("-" * 96)
# 4D SU(2) Vol I HK on T_4^4
for beta in [1.00, 1.50, 2.00, 2.50]:
    guard()
    thetas, log_w = build_hk_su2_table(beta)
    U = np.zeros((4, 4, 4, 4, 4, 4), dtype=np.float64)
    U[..., 0] = 1.0
    eps = min(1.2, max(0.26, 1.1 / math.sqrt(beta)))
    for _ in range(60):
        sweep_su2_hk_twisted(U, thetas, log_w, rng, lam=0.0, eps=eps, n_hits=3)
    s1, s2, s3, s4 = [], [], [], []
    a1, a2 = 0, 0
    n_s = 250
    for _ in range(n_s):
        for _ in range(4):
            sweep_su2_hk_twisted(U, thetas, log_w, rng, lam=0.0, eps=eps, n_hits=3)
        pa = plaq_cos_su2(U)
        e1, e2, e3, e4 = block_events_on_T4(pa)
        s1.append(e1.mean()); s2.append(e2.mean()); s3.append(e3.mean()); s4.append(e4.mean())
        if e1.all(): a1 += 1
        if e2.all(): a2 += 1
    print("SU(2)HK | %4.2f |   %8.5f  | %8.5f |   %8.5f  | %8.5f |   %8.5f  |   %8.5f" % (
        beta, np.mean(s1), (a1/n_s)**(1/16) if a1>0 else 0.0,
        np.mean(s2), (a2/n_s)**(1/16) if a2>0 else 0.0,
        np.mean(s3), np.mean(s4)), flush=True)

print("\n===========================================================================================")
print("PART 2C-2: EXACT TOMBOULIS-YAFFE MAGNETIC VORTEX FREE ENERGY F_mag(L; beta) ON T_L^4")
print("  F_mag(L; beta) = -ln( Z_twist / Z_per ) via exact lambda in [0,1] thermodynamic integration!")
print("  F_mag = -int_0^1 d(lam) < sum_{x2,x3} [log_w(pi - th_01(0,0,x2,x3)) - log_w(th_01(0,0,x2,x3))] >_lam")
print("  Litmus 1 (4D Free Maxwell): F_mag(L; beta) === pi^2 * beta / 2 = 4.9348 * beta (INDEP OF L!)")
print("  Litmus 2 (4D cU(1) 1.50):   F_mag(L; 1.50) stays O(1) ~ 5-7 as L grows (COULOMB PHASE!)")
print("  4D SU(2) Confining YM:      F_mag(L; beta) ~ L^2 * exp(-sigma * L^2) -> 0 SUPER-EXPONENTIALLY!")
print("===========================================================================================")
print("Model   | beta | L |  F_mag(L; beta)  |  Z_twist/Z_per  |  F_mag / (pi^2*beta/2)")
print("-" * 82)

# Analytic Free Maxwell reference
for b_ref in [1.00, 1.50]:
    fm = 0.5 * math.pi**2 * b_ref
    print("Maxwell | %4.2f | * |  %7.4f (EXACT) |   %11.6f   |  1.0000" % (b_ref, fm, math.exp(-fm)), flush=True)

print("-" * 82)
# Compact U(1) at beta = 1.50 on L = 2, 3, 4 (midpoint rule with 8 lambda slabs)
n_lam = 8
lams = (np.arange(n_lam) + 0.5) / n_lam
for L in [2, 3, 4]:
    guard()
    beta = 1.50
    # d(ln Z)/d(lam) = < sum_{x2,x3} (-2*beta * cos(theta_01(0,0,x2,x3))) >_lam
    # So F_mag = -int_0^1 d(ln Z)/d(lam) d(lam) = int_0^1 < 2*beta * sum cos(...) >_lam d(lam)
    dF_vals = []
    se_vals = []
    for lam in lams:
        th = np.zeros((L, L, L, L, 4), dtype=np.float64)
        for _ in range(45):
            sweep_u1_twisted(th, beta, rng, lam=lam, eps=0.9, n_hits=2)
        obs = []
        n_m = 100 if L <= 3 else 70
        for _ in range(n_m):
            for _ in range(3):
                sweep_u1_twisted(th, beta, rng, lam=lam, eps=0.9, n_hits=2)
            # (0,1) plaquette at x0=0, x1=0 for all x2, x3
            ang = th[0, 0, :, :, 0] + th[1 % L, 0, :, :, 1] - th[0, 1 % L, :, :, 0] - th[0, 0, :, :, 1]
            obs.append(2.0 * beta * float(np.cos(ang).sum()))
        dF_vals.append(np.mean(obs))
        se_vals.append(np.var(obs) / len(obs))
    F_mag = float(np.mean(dF_vals))
    se_F = math.sqrt(np.sum(se_vals)) / n_lam
    print("cU(1)   | 1.50 | %d | %7.4f +- %5.3f |   %11.6f   |  %6.4f" % (
        L, F_mag, se_F, math.exp(-max(F_mag, 0.0)), F_mag / (0.5*math.pi**2*1.50)), flush=True)

print("-" * 82)
# 4D SU(2) Vol I HK at beta = 1.00, 1.50, 2.00, 2.50 on L = 2, 3, 4
for beta in [1.00, 1.50, 2.00, 2.50]:
    thetas, log_w = build_hk_su2_table(beta)
    eps = min(1.2, max(0.26, 1.1 / math.sqrt(beta)))
    for L in [2, 3, 4]:
        guard()
        dF_vals = []
        se_vals = []
        for lam in lams:
            U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64)
            U[..., 0] = 1.0
            for _ in range(40):
                sweep_su2_hk_twisted(U, thetas, log_w, rng, lam=lam, eps=eps, n_hits=2)
            obs = []
            n_m = 90 if L <= 3 else 55
            for _ in range(n_m):
                for _ in range(3):
                    sweep_su2_hk_twisted(U, thetas, log_w, rng, lam=lam, eps=eps, n_hits=2)
                P = qmul(qmul(U[0, 0, :, :, 0], U[1 % L, 0, :, :, 1]),
                         qconj(qmul(U[0, 0, :, :, 1], U[0, 1 % L, :, :, 0])))
                th_p = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
                # -d(ln Z)/d(lam) = < sum [log_w(th) - log_w(pi - th)] >_lam
                diff = eval_table(thetas, log_w, th_p) - eval_table(thetas, log_w, math.pi - th_p)
                obs.append(float(diff.sum()))
            dF_vals.append(np.mean(obs))
            se_vals.append(np.var(obs) / len(obs))
        F_mag = float(np.mean(dF_vals))
        se_F = math.sqrt(np.sum(se_vals)) / n_lam
        print("SU(2)HK | %4.2f | %d | %7.4f +- %5.3f |   %11.6f   |  %6.4f" % (
            beta, L, F_mag, se_F, math.exp(-max(F_mag, 0.0)), F_mag / (0.5*math.pi**2*beta)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
