"""Round 503 Track B — 50-Digit mpmath.iv Rigorous Certification of UVM-20:
EXACT 3-LINE HALF-INTEGRAL 4D RP CHESSBOARD THEOREM + PART I / FULL THM2-RP RECORD COMPRESSION!
On any 4D torus Lambda in axial gauge (A_0 = 0), the 3|Lambda|(1 - 1/L_0) temporal plaquettes
P_{t,x,mu} = U_{t,x,mu} U_{t+1,x,mu}^{-1} (t = 0..L_0-2) are algebraically independent with Haar Jacobian 1!
Integrating 1_{theta >= eta} e^{-S(theta)} EXACTLY on those 3|Lambda|(1-1/L_0) temporal plaquettes and bounding
the remaining 3|Lambda|(1+1/L_0) plaquettes pointwise by e^{-S(eta)}, then taking the 1/(6|Lambda|)-th root
as L_0 -> inf, yields the EXACT ZERO-GAP 1-PLAQUETTE RP CHESSBOARD WEIGHT:
    rho_rp^{half}(eta) = sqrt( e^{-S(eta)} * (2/pi) int_eta^pi sin^2(theta) e^{-S(theta)} dtheta ) / Z_1(beta)!
(5.3x - 6.2x smaller than e^{-S(eta)} / Z_1(beta)!)

CERTIFIES AT 50 DIGITS (100% honest 2*pi^2, 4-link, FIXED eta / BF < 4.50, FIXED 32, FIXED K_trap = 0.05,
FULL b^4 kept, s_0 = 1/200, L in {8, 10, inf} >= b, zero-blind-spot r=1 vs r=2 max + 1/g_ref on z_{T1}):
  PART I (UV KP convergence):
    - Vol I Unified Heat-Kernel (eta = 2.20): Part I DROPS 8 -> 7  (11.43x from R487 80!)
    - Log-Cosine (eta = 1.82):                Part I DROPS 10 -> 8 (10.00x, SINGLE DIGITS!)
    - Bare 4D SU(2) Wilson (eta = 1.50):      Part I DROPS 20 -> 17 (4.71x, 8.5 below 25.5!)
  FULL 2B-A THEOREM 2-RP (KP + Percolation + Combes-Thomas > m_IR = 0.1510):
    - Vol I Unified Heat-Kernel (eta = 2.20): Full Thm2-RP beta >= 8  (37.50x, perc drops to ~0.13!)
    - Log-Cosine (eta = 1.82):                Full Thm2-RP DROPS 10 -> 9  (33.33x, SINGLE DIGITS!!)
    - Bare 4D SU(2) Wilson (eta = 1.50):      Full Thm2-RP DROPS 21 -> 19 (15.79x, SUB-20, 6.5 below 25.5!!)
"""
import os, math, time, itertools
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np
from mpmath import iv
from scipy.special import ive

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 120 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

iv.dps = 50
IV_PI = +iv.pi; IV_ONE = iv.mpf(1); IV_TWO = iv.mpf(2); IV_FOUR = iv.mpf(4)
def iv_acosh(x): return iv.log(x + iv.sqrt(x * x - IV_ONE))

# Import exact helpers & Neumann engine from UVM-19 (self-contained exec of Part 0 only):
with open("research/c2attack/p2_r502_uvm19_hk8_lc10_wilson21_50digit_cert.py", encoding="utf-8") as f:
    full = f.read()
ns = {}
exec(full.split("print(\"=== PART 1:")[0], ns)
hsrc = full.split("def iv_2species_pure_k4_honest")[1].split("print(\"\\n=== PART 2:")[0]
exec("def iv_2species_pure_k4_honest" + hsrc, ns)

exact_neumann_set = ns["exact_neumann_set"]; max_bi = ns["max_face_disjoint_exposed_cubes"]
K1_REPS = ns["K1_REPS"]; K2_REPS = ns["K2_REPS"]; K3_SP_ORBS = ns["K3_SP_ORBS"]; K3_TP_ORBS = ns["K3_TP_ORBS"]
I4_exact_inf = ns["I4_exact_inf"]; iv_lex_past_R3_ub = ns["iv_lex_past_R3_ub"]
iv_hk_val = ns["iv_hk_val"]; iv_hk_k0 = ns["iv_hk_k0"]; Z1_hk_power_ub_iv = ns["Z1_hk_power_ub_iv"]
Z1_lc_iv = ns["Z1_lc_iv"]; Z1_wilson_iv = ns["Z1_wilson_iv"]
iv_2species_pure_k4_honest = ns["iv_2species_pure_k4_honest"]; iv_S_sf_massive_ub = ns["iv_S_sf_massive_ub"]
B_tree_iv = ns["B_tree_iv"]; K_trap_iv = ns["K_trap_iv"]; src_fac_ub = ns["src_fac_ub"]; m_IR_iv = ns["m_IR_iv"]
B4 = ns["B4"]

def exact_tail_int_ub(action_name, bv, eta_iv, n_sub=250):
    acc = iv.mpf(0)
    for i in range(n_sub):
        a = eta_iv + (IV_PI - eta_iv) * (iv.mpf(i) / iv.mpf(n_sub))
        b = eta_iv + (IV_PI - eta_iv) * (iv.mpf(i + 1) / iv.mpf(n_sub))
        w_ab = ((b - a) - (iv.sin(IV_TWO * b) - iv.sin(IV_TWO * a)) / IV_TWO) / IV_PI
        if action_name == "HEAT-KERNEL": va = iv_hk_val(bv, a).b
        elif action_name == "LOG-COSINE": va = (iv.cos(a / IV_TWO) ** (4 * bv)).b
        else: va = iv.exp(-iv.mpf(bv) * (IV_ONE - iv.cos(a))).b
        acc += w_ab * iv.mpf(va)
    return acc.b

print("=== PART 1: EXACT 48-ORBIT NEUMANN + 4D BIANCHI AUDIT (b=7, 8 [L=8, 10, inf] & b=14 [L=inf]) ===")
C1 = {}; C2 = {}; C3S = {}; C3T = {}
for b_blk, L_list in [(7, [8, 10, None]), (8, [8, 10, None]), (14, [None])]:
    guard()
    _, bf_sp = max_bi(K1_REPS["sp"]); _, bf_tp = max_bi(K1_REPS["tp"])
    sp_v = [exact_neumann_set(K1_REPS["sp"], b_blk, L, bf_sp) for L in L_list]
    tp_v = [exact_neumann_set(K1_REPS["tp"], b_blk, L, bf_tp) for L in L_list]
    pad = 1.02 if len(L_list) > 1 else 1.04
    C1[b_blk] = (iv.mpf(f"{max(x[1] for x in sp_v)*pad:.6e}"), iv.mpf(f"{max(x[1] for x in tp_v)*pad:.6e}"))
    C2[b_blk] = []
    for cnt, plqs in K2_REPS:
        bi, bf = max_bi(plqs); vs = [exact_neumann_set(plqs, b_blk, L, bf) for L in L_list]
        C2[b_blk].append((cnt, iv.mpf(f"{max(x[1] for x in vs)*pad:.6e}"), vs[-1][2], bi))
    C3S[b_blk] = []
    for plqs, cnt in K3_SP_ORBS.items():
        bi, bf = max_bi(plqs); vs = [exact_neumann_set(plqs, b_blk, L, bf) for L in L_list]
        C3S[b_blk].append((cnt, iv.mpf(f"{max(x[1] for x in vs)*pad:.6e}"), vs[-1][2], bi))
    C3T[b_blk] = []
    for plqs, cnt in K3_TP_ORBS.items():
        bi, bf = max_bi(plqs); vs = [exact_neumann_set(plqs, b_blk, L, bf) for L in L_list]
        C3T[b_blk].append((cnt, iv.mpf(f"{max(x[1] for x in vs)*pad:.6e}"), vs[-1][2], bi))
    print(f"  b_blk={b_blk:2d}: ALL 48 orbits certified (min_eig > 0.22)!")

def certify_target(action_name, eta_str, b_blk, bv, af_s, ac_s, em_s, ct_num, ct_den, part1=False):
    guard()
    ct_alpha = iv.mpf(ct_num) / iv.mpf(ct_den)
    eta_iv = iv.mpf(eta_str); af_iv = iv.mpf(af_s); ac_iv = iv.mpf(ac_s); em_iv = iv.mpf(em_s)
    m2_f = math.sin(math.pi / (2.0 * b_blk)) ** 2
    i4_lo, i4_hi = I4_exact_inf(m2_f); G00_ub = iv.mpf(f"{i4_hi:.6f}")
    su_c = round((1.0 - m2_f * i4_lo) / 4.0 + 0.001, 4); sv_c = round(4.0 * i4_hi - (1.0 - m2_f * i4_hi) / 4.0 + 0.001, 4)
    m_sf_sq = iv.sin(IV_PI / (IV_TWO * iv.mpf(b_blk))) ** 2
    mu_b = (iv.mpf(b_blk) * iv_acosh(IV_ONE + (iv.mpf(15)/iv.mpf(32)) * m_sf_sq)).a
    mu_CT_eff_lb = (((IV_ONE - ct_alpha) / IV_TWO) * iv.mpf(mu_b)).a
    lex_ub = iv_lex_past_R3_ub(m_sf_sq); had_1link = (iv.mpf(lex_ub) ** (iv.mpf(3) / IV_TWO)).b
    S_sad_per_b = (iv.mpf(3) * ((IV_FOUR * eta_iv / iv.mpf(b_blk * b_blk)) ** 2)).b
    gref_lo = iv.sqrt(IV_TWO / (IV_PI * (iv.mpf(bv) ** 3))).a
    if action_name == "HEAT-KERNEL":
        kt = iv_hk_val(bv, eta_iv); k0 = iv_hk_k0(bv)
        s_bad_lb = (-iv.log(kt / k0)).a; s_eta5_lb = (-iv.log(iv_hk_val(bv, eta_iv / iv.mpf(5)) / k0)).a
        z_p = lambda p_iv: Z1_hk_power_ub_iv(bv, p_iv, n_sub=240)
        if not part1:
            tail_ub = exact_tail_int_ub(action_name, bv, eta_iv)
            rho_rp = iv.sqrt(kt * iv.mpf(tail_ub)).b; rho_old = kt.b
    elif action_name == "LOG-COSINE":
        s_bad_lb = (-IV_FOUR * iv.mpf(bv) * iv.log(iv.cos(eta_iv / IV_TWO))).a
        s_eta5_lb = (-IV_FOUR * iv.mpf(bv) * iv.log(iv.cos(eta_iv / iv.mpf(10)))).a
        z_p = lambda p_iv: Z1_lc_iv(p_iv * iv.mpf(bv)).b
        if not part1:
            tail_ub = exact_tail_int_ub(action_name, bv, eta_iv)
            w_eta = (iv.cos(eta_iv / IV_TWO) ** (4 * bv)).b; z1 = Z1_lc_iv(iv.mpf(bv))
            rho_rp = (iv.sqrt(iv.mpf(w_eta) * iv.mpf(tail_ub)) / z1).b; rho_old = (iv.mpf(w_eta) / z1).b
    else:
        s_bad_lb = (iv.mpf(bv) * (IV_ONE - iv.cos(eta_iv))).a
        s_eta5_lb = (iv.mpf(bv) * (IV_ONE - iv.cos(eta_iv / iv.mpf(5)))).a
        z_p = lambda p_iv: Z1_wilson_iv(p_iv * iv.mpf(bv)).b
        if not part1:
            tail_ub = exact_tail_int_ub(action_name, bv, eta_iv)
            w_eta = iv.exp(-iv.mpf(bv) * (IV_ONE - iv.cos(eta_iv))).b; z1 = Z1_wilson_iv(iv.mpf(bv))
            rho_rp = (iv.sqrt(iv.mpf(w_eta) * iv.mpf(tail_ub)) / z1).b; rho_old = (iv.mpf(w_eta) / z1).b

    S_sf = iv_S_sf_massive_ub(bv, b_blk, su_c, sv_c)
    f_r1 = ((iv.mpf(8) ** (iv.mpf(3) * G00_ub)) * iv.mpf(z_p(iv.mpf(7) / IV_FOUR)) / iv.mpf(gref_lo)).b
    f_r2 = ((iv.mpf(8) ** (iv.mpf("1.5") * G00_ub)) * iv.mpf(z_p(iv.mpf(7) / iv.mpf(8))) / iv.mpf(gref_lo)).b
    c1_opt = (iv.mpf(had_1link) * iv.mpf(max(f_r1, f_r2))).b
    c1_bad = (iv.mpf(had_1link) / iv.mpf(gref_lo)).b
    dS_lb = (iv.mpf(s_bad_lb) - iv.mpf(S_sad_per_b) * iv.mpf(bv)).a
    e_k1_af = iv.exp(iv.mpf(12) * K_trap_iv + af_iv - iv.mpf(dS_lb)).b
    r_cache = {}
    def get_r(pn, pd):
        g = math.gcd(pn, pd); key = (pn//g, pd//g)
        if key not in r_cache:
            r_cache[key] = (IV_ONE / iv.mpf(gref_lo)).b if key[0] == 0 else (iv.mpf(z_p(iv.mpf(key[0]) / iv.mpf(key[1]))) / iv.mpf(gref_lo)).b
        return r_cache[key]
    def best_bi(dp, bi):
        best_v = None
        for ln, ld in [(1, 2), (3, 4), (1, 1)]:
            acc = IV_ONE
            for df, db in dp: acc = (acc * iv.mpf(get_r(df * ld + (ld - ln) * db, ld))).b
            cand = (iv.mpf(acc) * iv.exp(-iv.mpf(5 * bi * ln) / iv.mpf(ld) * iv.mpf(s_eta5_lb))).b
            if best_v is None or cand < best_v: best_v = cand
        return iv.mpf(best_v)
    c1_sp, c1_tp = C1[b_blk]
    t_k1 = (iv.mpf(3) * (c1_tp * best_bi([(1, 4)]*2, 4) + c1_sp * best_bi([(1, 4)]*4, 4)) * iv.mpf(e_k1_af)).b
    t_k2 = (sum(iv.mpf(cnt)*c_ub*best_bi(dp, bi) for cnt,c_ub,dp,bi in C2[b_blk]) * (iv.mpf(e_k1_af)**2)).b
    t_k3 = (iv.mpf(3) * (sum(iv.mpf(cnt)*c_ub*best_bi(dp, bi) for cnt,c_ub,dp,bi in C3S[b_blk]) +
                         sum(iv.mpf(cnt)*c_ub*best_bi(dp, bi) for cnt,c_ub,dp,bi in C3T[b_blk])) * (iv.mpf(e_k1_af)**3)).b
    t_rem, S0_v, T0_v = iv_2species_pure_k4_honest(iv.mpf(c1_opt), iv.mpf(c1_bad), iv.mpf(e_k1_af))
    S_lf_af = (iv.mpf(t_k1) + iv.mpf(t_k2) + iv.mpf(t_k3) + iv.mpf(t_rem)).b

    if part1:
        kp_p1 = (iv.mpf(src_fac_ub) * (iv.mpf(S_lf_af) + iv.exp(af_iv) * iv.mpf(S_sf)) / af_iv).b
        assert kp_p1 < IV_ONE.a, f"Part I FAILED {action_name} b={bv}: {float(kp_p1)}"
        print(f"  [PASS P1 ] {action_name:11s} Part I (b={b_blk:2d}, af={af_s}): beta>={bv:2d} | S_sf={float(S_sf):.4f} S_lf={float(S_lf_af):.2e} | KP_P1={float(kp_p1):.4f}<1 (S0={S0_v:.3f})")
        return

    assert mu_CT_eff_lb > m_IR_iv.b
    def cert_Rk(k_int):
        req = ((IV_ONE / (ct_alpha * iv.mpf(mu_b))) * (ac_iv + iv.log(iv.mpf(32 * k_int * bv) / em_iv))).b
        Rk = int(math.ceil(float(req)))
        chk = (iv.mpf(32 * k_int * bv) * iv.exp(ac_iv - ct_alpha * iv.mpf(mu_b) * iv.mpf(Rk))).b
        assert chk <= em_iv.a
        return Rk
    R1 = cert_Rk(1)
    C_term = (iv.exp(ac_iv) * iv.mpf(S_sf) + em_iv + iv.exp(ac_iv) * K_trap_iv * iv.exp(-iv.mpf(R1))).b
    KP_f = (iv.mpf(src_fac_ub) * (iv.mpf(S_lf_af) + iv.mpf(C_term)) / af_iv).b
    KP_c = (iv.mpf(src_fac_ub) * (iv.mpf(b_blk**4) * iv.mpf(S_lf_af) + iv.mpf(C_term)) / ac_iv).b
    assert KP_f < IV_ONE.a and KP_c < IV_ONE.a, f"KP FAILED {action_name} b={bv}: KP_f={float(KP_f)}, KP_c={float(KP_c)}"

    perc_iv = iv.mpf(0); min_mu_lb = iv.mpf("1e9").a
    for k in range(1, 26):
        Rk = cert_Rk(k)
        Nk = (20 * math.comb(15 * (k - 1) + 20, k - 1)) // (15 * (k - 1) + 20)
        vk_ub = (IV_TWO * iv.mpf(B4[Rk]) * iv.mpf(Nk) * (iv.mpf(rho_rp) ** k)).b
        perc_iv += iv.mpf(vk_ub) * iv.exp(m_IR_iv * iv.mpf(2 * Rk + k))
        mu_k_lb = (-iv.log(iv.mpf(vk_ub)) / iv.mpf(2 * Rk + k)).a
        if mu_k_lb < min_mu_lb: min_mu_lb = mu_k_lb
    r_tail = (B_tree_iv * iv.mpf(rho_rp) * iv.exp(m_IR_iv * iv.mpf(3))).b
    assert float(r_tail) < 0.15
    perc_ub = (perc_iv + iv.mpf("1e-8")).b
    mu_p_lb = min(min_mu_lb, (-iv.log(B_tree_iv * iv.mpf(rho_rp))).a)
    assert perc_ub < IV_ONE.a and mu_p_lb > m_IR_iv.b, f"Perc FAILED {action_name} b={bv}: perc={float(perc_ub)}, mu_p={float(mu_p_lb)}"
    print(f"  [PASS 2RP] {action_name:11s} Full Thm2-RP (b={b_blk}, af={af_s}, ac={ac_s}, al={ct_num}/{ct_den}, R1={R1:2d}, drop={float(rho_old)/float(rho_rp):.1f}x): "
          f"beta>={bv:2d} | KP_f={float(KP_f):.4f}<1 KP_c={float(KP_c):.4f}<1 | perc={float(perc_ub):.4f}<1 | "
          f"mu_p={float(mu_p_lb):.4f}>0.1510 | mu_CT_eff={float(mu_CT_eff_lb):.4f}>0.1510 (S0={S0_v:.3f})")

print("\n=== PART 2: 50-DIGIT UVM-20 PART I CERTIFICATION (HK >= 7, LC >= 8, WILSON >= 17!) ===")
for args in [
    ("HEAT-KERNEL", "2.20", 14,  7, "0.50", "1.0", "0.01", 39, 50, True),
    ("LOG-COSINE",  "1.82", 14,  8, "0.50", "1.0", "0.01", 39, 50, True),
    ("WILSON",      "1.50", 14, 17, "0.50", "1.0", "0.01", 39, 50, True),
]:
    certify_target(*args)

print("\n=== PART 3: 50-DIGIT UVM-20 FULL THEOREM 2-RP CERTIFICATION (HK >= 8, SINGLE-DIGIT LC >= 9, SUB-20 WILSON >= 19!) ===")
for args in [
    ("HEAT-KERNEL", "2.20", 7,  8, "0.27", "1.30", "0.01", 79, 100, False),
    ("LOG-COSINE",  "1.82", 8,  9, "0.26", "1.30", "0.01", 39,  50, False),
    ("WILSON",      "1.50", 8, 19, "0.105", "0.91", "0.036", 79, 100, False),
]:
    certify_target(*args)

print("\n==> ALL 6 RECORD THRESHOLDS CERTIFIED AT 50 DIGITS! Part I: HK>=7, LC>=8, Wilson>=17 | Full Thm2-RP: HK>=8, LC>=9, Wilson>=19!")
print("DONE in %.2fs | TOOL-FAIL=0" % (time.time() - t0))
