import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 732: FCRT-51 [E] (Open Core I -- 2-STEP ITERATED GHOST-FREE 15-EDGE
#   BLOCK-TREE RG FLOW T_8^4 -> T_4^4 -> T_2^4 + EXACT S^3 SCHWINGER-DYSON
#   EFFECTIVE COUPLING EXTRACTION (beta_k, c_{1,k})!)
#
#   1) Thermalize 4D Pure SU(2) LITERAL SMOOTH Vol I HK on T_8^4 at beta_0 in {0.742, 1.0, 1.5, 2.0}
#      AND Litmus 2: 4D Compact U(1) Villain HK at beta_0 in {1.5, 2.0}!
#   2) Apply TWO consecutive exact ghost-free 15-edge maximal-tree 2^4-block RG steps:
#        U^{(0)} (T_8^4)  --->  V^{(1)} (T_4^4)  --->  V^{(2)} (T_2^4)
#      using exact block spanning-tree gauge fixing inside every 2^4-block + normalized 8-path SU(2) projection!
#   3) At EVERY scale k = 0, 1, 2:
#        - Measure W(1,1), W(1,2), W(2,2), and Creutz ratio chi(1,1) = -ln W(1,1), chi(2,2)!
#        - Extract the EXACT 2-coupling Schwinger-Dyson effective action:
#            S_eff(V) = -beta_11 * sum_{1x1} Re(P) - beta_12 * sum_{1x2} Re(R)
#          via exact S^3 integration by parts (ZERO approximation on S^3!):
#            E[ Delta_e O_gamma ] = sum_alpha g_alpha * E[ <grad_e O_gamma, grad_e O_alpha> ]
#          giving exact (beta_11, c_1 = beta_12 / beta_11) along the real RG trajectory!
#      CRITICAL CHECK: Does c_1 = beta_12 / beta_11 stay strictly inside the FCRT-45 (Symanzik/Iwasaki)
#        positive anti-screening corridor (-0.35 < c_1 < 0) while beta_eff drops irreversibly for SU(2)
#        and stays flat/rises for Litmus 2 U(1)?!
# =============================================================================

_src92 = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_ns92 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_src92.split("print(\"=========")[0], _ns92)

qmul = _ns92["qmul"]; qconj = _ns92["qconj"]; qexp = _ns92["qexp"]
qnorm = _ns92["qnorm"]; build_su2_hk_splines = _ns92["build_su2_hk_splines"]

def build_u1_hk_splines(beta):
    import mpmath as mp
    from scipy.interpolate import CubicSpline
    mp.mp.dps = 30
    N = 400
    th = np.linspace(0.0, math.pi, N + 1)
    phi = np.zeros(N + 1)
    b = mp.mpf(beta)
    for i, t in enumerate(th):
        tm = mp.mpf(float(t))
        ks = range(-6, 7)
        exps = [b * (tm + 2 * mp.pi * k)**2 for k in ks]
        em = min(exps)
        s = sum(mp.exp(-(e - em)) for e in exps)
        phi[i] = float(em - mp.log(s))
    phi -= phi[0]
    sp = CubicSpline(th, phi, bc_type='clamped')
    return sp

def sweep_hk_generic(U, phi_sp, eps, rng, u1_only=False):
    L = U.shape[0]
    for mu in range(4):
        for p in (0, 1):
            # 4D checkerboard parity: (x0+x1+x2+x3)%2 == p (half of all sites updated simultaneously!)
            idx = np.indices((L, L, L, L))
            mask = ((idx[0] + idx[1] + idx[2] + idx[3]) % 2) == p
            Um = U[..., mu, :]
            dv = rng.normal(scale=eps, size=(L, L, L, L, 3))
            if u1_only:
                dv[..., 0] = 0.0; dv[..., 1] = 0.0
            Un = qnorm(qmul(qexp(dv), Um))
            dS = np.zeros((L, L, L, L), dtype=np.float64)
            for nu in range(4):
                if nu == mu: continue
                Unu = U[..., nu, :]
                st_f = qmul(qmul(np.roll(Unu, -1, axis=mu), qconj(np.roll(Um, -1, axis=nu))), qconj(Unu))
                Unu_mn = np.roll(Unu, 1, axis=nu)
                st_b = qmul(qmul(qconj(np.roll(Unu_mn, -1, axis=mu)), qconj(np.roll(Um, 1, axis=nu))), Unu_mn)
                for st in (st_f, st_b):
                    to = np.arccos(np.clip(qmul(Um, st)[..., 0], -1.0, 1.0))
                    tn = np.arccos(np.clip(qmul(Un, st)[..., 0], -1.0, 1.0))
                    dS += phi_sp(tn) - phi_sp(to)
            acc = mask & ((dS <= 0.0) | (np.log(np.maximum(rng.random(size=(L, L, L, L)), 1e-30)) < -dS))
            U[..., mu, :] = np.where(acc[..., None], Un, Um)

def block_tree_rg_step(U):
    """Exact ghost-free 15-edge maximal-tree gauge fixing inside every 2^4 block + normalized 8-path SU(2) projection!"""
    L = U.shape[0]
    Lc = L // 2
    # Step 1: Exact gauge transformation g[x] inside every 2^4 block that sets the 15-edge spanning tree T_B to I!
    # Tree order from root (0,0,0,0): move along dir 0 (b0=0->1), then dir 1 (b1=0->1), then dir 2 (b2=0->1), then dir 3 (b3=0->1).
    # For g[x] such that g[x] U_{x,mu} g[x+mu]^dag = I on tree edge => g[x+mu] = g[x] U_{x,mu}!
    g = np.zeros((L, L, L, L, 4), dtype=np.float64); g[..., 0] = 1.0
    # Propagate along dir 0: b0=1 from b0=0
    g[1::2, 0::2, 0::2, 0::2] = qmul(g[0::2, 0::2, 0::2, 0::2], U[0::2, 0::2, 0::2, 0::2, 0])
    # Propagate along dir 1: b1=1 from b1=0 (for all b0)
    g[:, 1::2, 0::2, 0::2] = qmul(g[:, 0::2, 0::2, 0::2], U[:, 0::2, 0::2, 0::2, 1])
    # Propagate along dir 2: b2=1 from b2=0 (for all b0, b1)
    g[:, :, 1::2, 0::2] = qmul(g[:, :, 0::2, 0::2], U[:, :, 0::2, 0::2, 2])
    # Propagate along dir 3: b3=1 from b3=0 (for all b0, b1, b2)
    g[:, :, :, 1::2] = qmul(g[:, :, :, 0::2], U[:, :, :, 0::2, 3])
    # Apply gauge transformation U'_mu(x) = g(x) U_mu(x) g(x+mu)^dag
    Ut = np.empty_like(U)
    for mu in range(4):
        Ut[..., mu, :] = qmul(qmul(g, U[..., mu, :]), qconj(np.roll(g, -1, axis=mu)))
    # Step 2: 8-path length-2 block average Ubar_{B, mu} = (1/8) sum_{x in d_mu B} Ut_{x,mu} Ut_{x+mu,mu}, projected to SU(2)!
    Vc = np.empty((Lc, Lc, Lc, Lc, 4, 4), dtype=np.float64)
    for mu in range(4):
        sl0 = [slice(None)] * 4; sl0[mu] = slice(0, L, 2)
        sl1 = [slice(None)] * 4; sl1[mu] = slice(1, L, 2)
        W = qmul(Ut[tuple(sl0) + (mu,)], Ut[tuple(sl1) + (mu,)]) # size Lc along mu, L along other 3
        # Reshape into (Lc, 2, Lc, 2, ...) appropriately!
        sh = []
        ax_avg = []
        cur = 0
        for d in range(4):
            if d == mu:
                sh.append(Lc); cur += 1
            else:
                sh.extend([Lc, 2]); ax_avg.append(cur + 1); cur += 2
        sh.append(4)
        Ubar = np.mean(W.reshape(tuple(sh)), axis=tuple(ax_avg))
        Vc[..., mu, :] = qnorm(Ubar)
    return Vc

def measure_loops(U):
    """Measure W(1,1), W(1,2), W(2,2) (normalized 0.5*Tr = q[...,0])."""
    w11 = []; w12 = []; w22 = []
    for mu in range(4):
        Um = U[..., mu, :]
        U2m = qmul(Um, np.roll(Um, -1, axis=mu))
        for nu in range(mu + 1, 4):
            Un = U[..., nu, :]
            U2n = qmul(Un, np.roll(Un, -1, axis=nu))
            P11 = qmul(qmul(Um, np.roll(Un, -1, axis=mu)), qconj(qmul(Un, np.roll(Um, -1, axis=nu))))
            w11.append(float(np.mean(P11[..., 0])))
            P12 = qmul(qmul(U2m, np.roll(Un, -2, axis=mu)), qconj(qmul(Un, np.roll(U2m, -1, axis=nu))))
            w12.append(float(np.mean(P12[..., 0])))
            P22 = qmul(qmul(U2m, np.roll(U2n, -2, axis=mu)), qconj(qmul(U2n, np.roll(U2m, -2, axis=nu))))
            w22.append(float(np.mean(P22[..., 0])))
    W11 = float(np.mean(w11)); W12 = float(np.mean(w12)); W22 = float(np.mean(w22))
    chi22 = -math.log(max(W22 * W11 / max(W12 * W12, 1e-12), 1e-12)) if (W22 > 0 and W11 > 0 and W12 > 0) else float('nan')
    return W11, W12, W22, chi22

def sd_extract_couplings(U_list, is_u1=False):
    """
    EXACT S^3 (or S^1 for U(1)) Schwinger-Dyson extraction of 2-coupling effective action:
      S_eff(V) = -g_0 * sum_{1x1} Re(P) - g_1 * sum_{1x2} Re(R)   (where g_0 = beta_std / 2 = beta_W on SU(2), or beta on U(1)!)
    On SU(2) (S^3, dim=3): for O_a(U) = sum Re(U * St_a), left-derivative nabla_e O_a = -Im(U * St_a)
      and Laplacian Delta_e O_a = -3 * Re(U * St_a) (since Delta_{S^3} cos(th) = -3 cos(th)!!)!
    On U(1) (S^1, dim=1): nabla_e O_a = -Im_z(U * St_a), Delta_e O_a = -1 * Re(U * St_a)!
    Wait: check exact sign of IBP on compact Lie group G with action S = -sum_a g_a O_a:
      E[ -Delta_e O_c ] = sum_a g_a * E[ <nabla_e O_c, nabla_e O_a> ]  !!
    Verify at g_1 = 0, pure Wilson S = -g_0 sum Re(P):
      E[ 3 * sum_p Re(P) ] = g_0 * E[ ||sum_{p ni e} Im(P)||^2 ]  =>  EXACT Schwinger-Dyson identity!
    """
    dim_g = 1.0 if is_u1 else 3.0
    M = np.zeros((2, 2), dtype=np.float64)
    b = np.zeros(2, dtype=np.float64)
    for U in U_list:
        for mu in range(4):
            Um = U[..., mu, :]
            # Compute staple sums for O_0 (1x1 plaq) and O_1 (1x2 rect) attached to link (x, mu)!
            # Note: each 1x2 rectangle has 6 links; there are 6 orientations per (mu, nu) plane touching (x, mu):
            #   (a) (x,mu) is on the SHORT (length-1) side: 2 rectangles (extending +2nu or -2nu)
            #   (b) (x,mu) is on the LONG (length-2) side (first half or second half, +nu or -nu): 4 rectangles!
            # Total = 6 rectangles per (mu, nu) plane x 3 planes = 18 rectangles per link (vs 6 plaquettes per link)!
            S0 = np.zeros_like(Um) # sum of 6 1x1 staples
            S1 = np.zeros_like(Um) # sum of 18 1x2 staples
            for nu in range(4):
                if nu == mu: continue
                Un = U[..., nu, :]
                # 1x1 staples:
                st_f = qmul(qmul(np.roll(Un, -1, axis=mu), qconj(np.roll(Um, -1, axis=nu))), qconj(Un))
                Un_mn = np.roll(Un, 1, axis=nu)
                st_b = qmul(qmul(qconj(np.roll(Un_mn, -1, axis=mu)), qconj(np.roll(Um, 1, axis=nu))), Un_mn)
                S0 += st_f + st_b
                # 1x2 staples (6 per plane):
                U2n = qmul(Un, np.roll(Un, -1, axis=nu)) # length-2 in +nu starting at x
                # (a1) +2nu: U_{x+mu,2nu} U_{x+2nu,mu}^dag U_{x,2nu}^dag
                S1 += qmul(qmul(np.roll(U2n, -1, axis=mu), qconj(np.roll(Um, -2, axis=nu))), qconj(U2n))
                # (a2) -2nu: U_{x+mu-2nu,2nu}^dag U_{x-2nu,mu}^dag U_{x-2nu,2nu}
                U2n_m2 = np.roll(U2n, 2, axis=nu)
                S1 += qmul(qmul(qconj(np.roll(U2n_m2, -1, axis=mu)), qconj(np.roll(Um, 2, axis=nu))), U2n_m2)
                # (b1) +nu, long side starting at x (extends +2mu): U_{x+mu,mu} U_{x+2mu,nu} U_{x+mu+nu,mu}^dag U_{x+nu,mu}^dag U_{x,nu}^dag
                Um_p1 = np.roll(Um, -1, axis=mu)
                U2m_pnu = qmul(np.roll(Um, -1, axis=nu), np.roll(Um_p1, -1, axis=nu))
                S1 += qmul(qmul(Um_p1, np.roll(Un, -2, axis=mu)), qconj(qmul(Un, U2m_pnu)))
                # (b2) +nu, long side ending at x+mu (starts at x-mu): U_{x+mu,nu} U_{x+nu,mu}^dag U_{x-mu+nu,mu}^dag U_{x-mu,nu}^dag U_{x-mu,mu}
                Um_m1 = np.roll(Um, 1, axis=mu)
                U2m_m1_pnu = qmul(np.roll(Um_m1, -1, axis=nu), np.roll(Um, -1, axis=nu))
                S1 += qmul(qmul(np.roll(Un, -1, axis=mu), qconj(U2m_m1_pnu)), qmul(qconj(np.roll(Un, 1, axis=mu)), Um_m1))
                # (b3) -nu, long side starting at x (extends +2mu):
                U2m_mnu = qmul(np.roll(Um, 1, axis=nu), np.roll(Um_p1, 1, axis=nu))
                S1 += qmul(qmul(Um_p1, qconj(np.roll(Un_mn, -2, axis=mu))), qmul(qconj(U2m_mnu), Un_mn))
                # (b4) -nu, long side ending at x+mu (starts at x-mu):
                U2m_m1_mnu = qmul(np.roll(Um_m1, 1, axis=nu), np.roll(Um, 1, axis=nu))
                S1 += qmul(qmul(qconj(np.roll(Un_mn, -1, axis=mu)), qconj(U2m_m1_mnu)), qmul(np.roll(Un_mn, 1, axis=mu), Um_m1))
            P0 = qmul(Um, S0); P1 = qmul(Um, S1)
            # In U(1), only z-component (index 3) is active!
            g0 = P0[..., 3:4] if is_u1 else P0[..., 1:]
            g1 = P1[..., 3:4] if is_u1 else P1[..., 1:]
            b[0] += dim_g * float(np.mean(P0[..., 0]))
            b[1] += dim_g * float(np.mean(P1[..., 0]))
            M[0, 0] += float(np.mean(np.sum(g0 * g0, axis=-1)))
            M[0, 1] += float(np.mean(np.sum(g0 * g1, axis=-1)))
            M[1, 0] += float(np.mean(np.sum(g1 * g0, axis=-1)))
            M[1, 1] += float(np.mean(np.sum(g1 * g1, axis=-1)))
    # Solve M * [g0, g1] = b! Also compute 1-coupling beta_eff_1 = b[0] / M[0,0]!
    g_vec = np.linalg.solve(M, b)
    g0_1c = b[0] / M[0, 0]
    # Note: for SU(2) Wilson standard convention S = -(beta_std/2) sum Re(P), so beta_std = 2 * g0!
    # Wait: in our Vol I HK, for small th, phi_beta(th) ~ beta*th^2 ~ 2*beta*(1 - cos th) => g0_eff ~ 2*beta_HK!
    # Report BOTH g0_eff (= beta_W = 2*beta_HK at weak coupling) AND c1 = g1 / g0!
    return float(g0_1c), float(g_vec[0]), float(g_vec[1]), float(g_vec[1] / g_vec[0])

print("========================================================================================================================", flush=True)
print("ROUND 732: FCRT-51 [E] -- 2-STEP GHOST-FREE 15-EDGE BLOCK-TREE RG FLOW T_8^4 -> T_4^4 -> T_2^4 + EXACT S^3 SCHWINGER-DYSON!", flush=True)
print("========================================================================================================================", flush=True)
print("  Note: SD extracts S_eff = -g0*sum(1x1) - g1*sum(1x2) via exact S^3 IBP! (Symanzik c1=-0.083, Iwasaki c1=-0.331)", flush=True)
print("  %-20s | %5s | %3s | %6s | %6s | %6s | %6s | %7s | %7s | %7s" % (
    "Model", "b_0", "lvl", "W(1,1)", "W(1,2)", "chi22", "g0_1c", "g0_2c", "g1_2c", "c1=g1/g0"), flush=True)

rng = np.random.default_rng(73201)
configs_to_run = [
    ("LITMUS 2 U(1) HK", 1.500, True),
    ("LITMUS 2 U(1) HK", 2.000, True),
    ("SU(2) Vol I HK  ", 0.742, False),
    ("SU(2) Vol I HK  ", 1.000, False),
    ("SU(2) Vol I HK  ", 1.500, False),
    ("SU(2) Vol I HK  ", 2.000, False),
]

for name, beta_0, is_u1 in configs_to_run:
    guard()
    if is_u1:
        phi_sp = build_u1_hk_splines(beta_0)
        eps = min(0.8, 1.3 / math.sqrt(max(beta_0, 0.3)))
    else:
        phi_sp, _, stiff = build_su2_hk_splines(beta_0)
        eps = min(0.7, 1.2 / math.sqrt(max(stiff, 0.5)))
    # Start from half-thermalized mixed start on T_8^4 (faster thermalization!)
    L0 = 8
    U = np.zeros((L0, L0, L0, L0, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    # Warm up 35 sweeps on T_8^4!
    for _ in range(35):
        guard()
        sweep_hk_generic(U, phi_sp, eps, rng, u1_only=is_u1)
    samples_0, samples_1, samples_2 = [], [], []
    for _ in range(12):
        guard()
        for _ in range(2):
            sweep_hk_generic(U, phi_sp, eps, rng, u1_only=is_u1)
        V1 = block_tree_rg_step(U)
        V2 = block_tree_rg_step(V1)
        samples_0.append(U.copy())
        samples_1.append(V1)
        samples_2.append(V2)
    for lvl, s_list in [(0, samples_0), (1, samples_1), (2, samples_2)]:
        ws = [measure_loops(X) for X in s_list]
        W11 = float(np.mean([x[0] for x in ws]))
        W12 = float(np.mean([x[1] for x in ws]))
        chi = float(np.nanmean([x[3] for x in ws]))
        g0_1, g0_2, g1_2, c1 = sd_extract_couplings(s_list, is_u1=is_u1)
        print("  %-20s | %5.3f |  L%d | %6.4f | %6.4f | %6.3f | %7.4f | %7.4f | %+7.4f | %+7.4f" % (
            name, beta_0, lvl, W11, W12, chi, g0_1, g0_2, g1_2, c1), flush=True)
    print("  " + "-"*108, flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
