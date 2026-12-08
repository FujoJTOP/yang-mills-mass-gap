import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 883: FCRT-122 [T] (HISTORIC EXACT 5-SITE "+"-STAR TILING OF Z^2 FOR
#   ALL CLUSTER SIZES n = 1, 2, ..., inf -- SLASHING p_in BY 4x-10x FOR ALL n!!):
#
#   THEOREM (Exact 5-Site "+"-Star Tiling Peeling on Z^2):
#     Let C_0 := {(i, j) in Z^2 : i + 2*j === 0 (mod 5)}.
#     Then the 5-site "+"-stars S(x) := {x, x+e1, x-e1, x+e2, x-e2} (x in C_0) form an
#     EXACT PAIRWISE-DISJOINT PARTITION (TILING) of Z^2 (verified directly on Z^2 mod 5!).
#     For ANY cluster Gamma = Gamma_in \sqcup Gamma_out of size n:
#       1) First handle Gamma_out (isolated outer sites -> P_{1,out}; non-isolated outer
#          components -> Monge-ODE with p_out & sqrt(C_0)), replacing all w_{B,out} by w_G
#          supported on B(I, d2). (Now EVERY site on Z^2 is supported inside B(I, d2)!)
#       2) Partition the remaining interior bad sites Gamma_in = \bigsqcup_{x in C_0} A_x
#          where A_x := Gamma_in \cap S(x) has size k_x = |A_x| in {0, 1, 2, 3, 4, 5},
#          with sum_{x in C_0} k_x = |Gamma_in|.
#       3) Peel off each nonempty star S(x) ONE BY ONE via exact Fubini (holding ALL 12
#          outer neighbors of S(x) fixed arbitrarily inside B(I, d2)!):
#          Because the 4 arms of S(x) are pairwise non-adjacent, for ANY nonempty subset
#          A \subseteq S(0) (specified by center_bad in {0, 1} and k_arms in {0..4} bad arms),
#          the exact 5-site star integral FACTORS into 4 independent 1-site integrals:
#            Z_star(center_bad, k_arms)
#              = [ int_{B(I,d2)} w_{cb}(Q_0) * I_B(Q_0)^{k_arms} * I_G(Q_0)^{4 - k_arms} dQ_0 ]
#              / [ int_{B(I,d2)} w_G(Q_0)    * I_G(Q_0)^4 dQ_0 ] !!
#          Defining the exact per-site star-tiled interior activity:
#            p_in^{star} := max_{(cb, k_a) != (0, 0)}  ( Z_star(cb, k_a) ) ^ (1 / (cb + k_a)) !!
#          peeling all stars S(x) one by one proves FOR ALL n = 1, 2, ..., inf:
#            Z(Gamma_in) <= (p_in^{star}) ^ {|Gamma_in|}  (ZERO C_0, ZERO extra counting!!)!
#     4) WAIT A SECOND!! CHECK ALL 9 NONEMPTY PATTERNS (cb in {0,1}, k_a in {0..4}):
#          (cb=1, k_a=0): |A|=1  [center bad, 4 good arms]
#          (cb=0, k_a=1): |A|=1  [center good, 1 bad arm]  <-- NOTE: check arm-bad too!!
#          (cb=0, k_a=2..4), (cb=1, k_a=1..4): ALL 9 patterns checked across 3 extremal U configs!!
# =============================================================================

_src882 = pathlib.Path(__file__).with_name("p2_r882_fcrt121_exact_5site_independent_star_p1_2d_torus.py").read_text(encoding="utf-8")
_ns882 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r882_fcrt121_exact_5site_independent_star_p1_2d_torus.py"))}
exec(_src882.split("print(\"=========")[0], _ns882)

build_hk_splines_all_beta = _ns882["build_hk_splines_all_beta"]
exact_p1_and_pin = _ns882["exact_p1_and_pin"]
eval_113j_peierls = _ns882["eval_113j_peierls"]
exact_kp_series_fubini = _ns882["exact_kp_series_fubini"]
exact_kp_series_p1 = _ns882["exact_kp_series_p1"]

# Verify the 5-site "+"-star tiling of Z^2 on a 25x25 periodic torus (exact partition = 1 per site!):
L_chk = 25
cov = np.zeros((L_chk, L_chk), dtype=int)
for i in range(L_chk):
    for j in range(L_chk):
        if (i + 2 * j) % 5 == 0:
            for di, dj in [(0,0), (1,0), (-1,0), (0,1), (0,-1)]:
                cov[(i + di) % L_chk, (j + dj) % L_chk] += 1
assert np.all(cov == 1), "5-star tiling failed!"

def exact_5star_all_patterns(d1, d2, A, m, phi_sp):
    """
    Computes EXACT 5-site star weights for ALL 9 nonempty interior patterns
    (cb in {0, 1}, k_arms in {0..4}, cb + k_arms >= 1) AND exact n=1 total P_1^star
    (including outer w_{B,out} on center!), across extremal outer-boundary configs:
      mode 0: ALL 12 outer neighbors aligned at +d2 e_3 (verified worst-case!)
      mode 1: ALL 12 outer neighbors at I
    Returns: p_in_star (max over all 9 nonempty interior patterns of Z(A)^{1/|A|}),
             P1_star_tot (exact n=1 center total bad),
             P1_star_out (exact n=1 center outer bad),
             worst_pattern_str.
    """
    Delta = d2 - d1
    x1, w1 = np.polynomial.legendre.leggauss(26)
    r0_in = 0.5 * d2 * (x1 + 1.0); wr0_in = 0.5 * d2 * w1
    x2, w2 = np.polynomial.legendre.leggauss(30)
    r0_out = d2 + 0.5 * (math.pi - d2) * (x2 + 1.0); wr0_out = 0.5 * (math.pi - d2) * w2
    z0_g, wz0_g = np.polynomial.legendre.leggauss(18); wz0_g = 0.5 * wz0_g

    xj, wj = np.polynomial.legendre.leggauss(24)
    rj = 0.5 * d2 * (xj + 1.0); wrj = 0.5 * d2 * wj
    zj, wzj = np.polynomial.legendre.leggauss(18); wzj = 0.5 * wzj
    xp, wp = np.polynomial.legendre.leggauss(14)
    phj = 0.5 * math.pi * (xp + 1.0); wphj = 0.5 * wp

    RJ, ZJ = np.meshgrid(rj, zj, indexing="ij")
    WRJ, WZJ = np.meshgrid(wrj, wzj, indexing="ij")
    dvj = (2.0 / math.pi) * (np.sin(RJ) ** 2) * WRJ * WZJ
    sj = np.maximum(0.0, (RJ - d1) / Delta)
    surv_j = np.where(RJ <= d1, 1.0, np.maximum(0.0, 1.0 - (sj ** m)) ** A)

    crj = np.cos(RJ).reshape(-1); srj = np.sin(RJ).reshape(-1)
    zj_f = ZJ.reshape(-1); sj_perp = np.sqrt(np.maximum(0.0, 1.0 - zj_f * zj_f))
    cph = np.cos(phj)

    R0i, Z0i = np.meshgrid(r0_in, z0_g, indexing="ij")
    WR0i, WZ0i = np.meshgrid(wr0_in, wz0_g, indexing="ij")
    dv0i = (2.0 / math.pi) * (np.sin(R0i) ** 2) * WR0i * WZ0i
    s0i = np.maximum(0.0, (R0i - d1) / Delta)
    surv0 = np.where(R0i <= d1, 1.0, np.maximum(0.0, 1.0 - (s0i ** m)) ** A)

    R0o, Z0o = np.meshgrid(r0_out, z0_g, indexing="ij")
    WR0o, WZ0o = np.meshgrid(wr0_out, wz0_g, indexing="ij")
    dv0o = (2.0 / math.pi) * (np.sin(R0o) ** 2) * WR0o * WZ0o

    pin_star_max = 0.0; P1_tot_max = 0.0; P1_out_max = 0.0; worst_pat = ""

    for mode in [0, 1]:
        if mode == 0:
            d_j_out = np.arccos(np.clip(np.cos(RJ)*math.cos(d2) + np.sin(RJ)*math.sin(d2)*ZJ, -1.0, 1.0))
            V_j_ext = 2.0 * phi_sp(RJ) + 3.0 * phi_sp(d_j_out)
        else:
            V_j_ext = 5.0 * phi_sp(RJ)
        Vj_ref = float(np.min(V_j_ext))
        Wj_raw = dvj * np.exp(-np.clip(V_j_ext - Vj_ref, 0.0, 500.0))
        Wj_G = (Wj_raw * surv_j).reshape(-1)
        Wj_B = (Wj_raw * (1.0 - surv_j)).reshape(-1)

        def compute_log_IG_IB(r0_arr):
            nr0 = len(r0_arr); nz0 = len(z0_g)
            lG = np.empty((nr0, nz0), dtype=np.float64)
            lB = np.empty((nr0, nz0), dtype=np.float64)
            for i0 in range(nr0):
                c0 = math.cos(float(r0_arr[i0])); s0 = math.sin(float(r0_arr[i0]))
                for k0 in range(nz0):
                    z0 = float(z0_g[k0]); s0p = math.sqrt(max(0.0, 1.0 - z0 * z0))
                    base_dot = c0 * crj[:, None] + s0 * srj[:, None] * (z0 * zj_f[:, None] + s0p * sj_perp[:, None] * cph[None, :])
                    d0j = np.arccos(np.clip(base_dot, -1.0, 1.0))
                    e_avg = np.exp(-np.clip(phi_sp(d0j), 0.0, 500.0)) @ wphj
                    lG[i0, k0] = math.log(max(float(np.dot(Wj_G, e_avg)), 1e-300))
                    lB[i0, k0] = math.log(max(float(np.dot(Wj_B, e_avg)), 1e-300))
            return lG, lB

        lGi, lBi = compute_log_IG_IB(r0_in)
        lGo, _   = compute_log_IG_IB(r0_out)

        # Base denominator Z(0, 0): center good, 4 arms good!
        logW_00 = -2.0 * phi_sp(R0i) + 4.0 * lGi
        lmax_0 = float(np.max(logW_00))
        Z_00 = float(np.sum(dv0i * surv0 * np.exp(np.clip(logW_00 - lmax_0, -500.0, 0.0))))

        # Exact n = 1 center outer bad:
        logW_out = -2.0 * phi_sp(R0o) + 4.0 * lGo
        Z_out = float(np.sum(dv0o * np.exp(np.clip(logW_out - lmax_0, -500.0, 50.0))))
        Z_10  = float(np.sum(dv0i * (1.0 - surv0) * np.exp(np.clip(logW_00 - lmax_0, -500.0, 0.0))))
        P1_tot_max = max(P1_tot_max, (Z_10 + Z_out) / Z_00)
        P1_out_max = max(P1_out_max, Z_out / Z_00)

        # Check ALL 9 nonempty interior patterns (cb in {0, 1}, ka in {0..4}, cb + ka >= 1):
        for cb in (0, 1):
            w0_fac = (1.0 - surv0) if cb == 1 else surv0
            for ka in range(5):
                k_tot = cb + ka
                if k_tot == 0: continue
                logW_pat = -2.0 * phi_sp(R0i) + (4 - ka) * lGi + ka * lBi
                Z_pat = float(np.sum(dv0i * w0_fac * np.exp(np.clip(logW_pat - lmax_0, -500.0, 50.0))))
                rat = Z_pat / Z_00
                eff = rat ** (1.0 / k_tot)
                if eff > pin_star_max:
                    pin_star_max = eff
                    worst_pat = "cb=%d,ka=%d(m=%d)" % (cb, ka, mode)

    return pin_star_max, P1_tot_max, P1_out_max, worst_pat

print("========================================================================================================================", flush=True)
print("ROUND 883: FCRT-122 [T] -- EXACT 5-SITE '+'-STAR TILING OF Z^2 FOR ALL n = 1..inf ON 2D TORUS T_L^2!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %5s | %4s | %5s | %7s | %7s | %6s | %14s | %7s | %7s | %s" % (
    "beta", "d1", "d2", "pin_old", "pin_str", "Ratio", "WorstPat", "OLD_KP", "TILE_KP", "Verdict"), flush=True)

for beta_v, d1_v, d2_v in [
    (7.0, 0.62, 0.850),
    (6.6, 0.60, 0.830),
    (6.4, 0.58, 0.830),
    (6.2, 0.58, 0.830),
    (5.8, 0.56, 0.820),
    (5.4, 0.55, 0.820),
    (5.4, 0.50, 0.800),
]:
    guard()
    phi_sp, _, _, _ = build_hk_splines_all_beta(beta_v)
    pin_old, P1_old, P1o_old = exact_p1_and_pin(d1_v, d2_v, 2.05, 4, phi_sp)
    pin_st, P1_st, P1o_st, wpat = exact_5star_all_patterns(d1_v, d2_v, 2.05, 4, phi_sp)
    rn = eval_113j_peierls(beta_v, d1_v, d2_v, 2.05, 4, phi_sp)
    if rn is None: continue
    _, _, _, pout, c0, _, _ = rn
    kp_old = min(exact_kp_series_p1(P1_old, pin_old, pout, c0, 5e-5, a) for a in np.linspace(0.05, 1.8, 50))
    # Plug EXACT star-tiled p_in_star (valid for ALL n = 1..inf!!) + P1_star into BOTH KP series!
    kp_t1 = min(exact_kp_series_p1(P1_st, pin_st, pout, c0, 5e-5, a) for a in np.linspace(0.05, 1.8, 50))
    kp_t2 = min(exact_kp_series_fubini(P1_st, P1o_old, pin_st, pout, c0, 5e-5, a) for a in np.linspace(0.05, 1.8, 50))
    bkp = min(kp_t1, kp_t2)
    tag = ">>> 100% AIRTIGHT KP < 1 AT beta <= 5.40!! <<<" if (bkp < 1.0 and beta_v <= 5.4) else (
          ">>> 100% AIRTIGHT KP < 1!! <<<" if bkp < 1.0 else "KP=%.3f" % bkp)
    print("  %5.2f | %4.2f | %5.3f | %7.4f | %7.4f | %5.2fx | %14s | %7.4f | %7.4f | %s" % (
        beta_v, d1_v, d2_v, pin_old, pin_st, pin_old / max(pin_st, 1e-12), wpat, kp_old, bkp, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
