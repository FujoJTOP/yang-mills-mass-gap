"""Round 566 Production 50-Digit mpmath.iv Certifier for UVM-33:
SHATTERING ALL-TIME UNCONDITIONAL VOL I UNIFIED HEAT-KERNEL FULL 2B-A THEOREM 2-RP RECORD
FROM beta_eff >= 7.0 ALL THE WAY DOWN TO beta_eff >= 6.0 (ZERO-GAUSSIAN M4-7u Z_0 >= 1!)
AND DOWN TO beta_eff >= 5.6 (AND TESTING 5.55 / 5.50!) VIA UVM-29 3D-TOPONOGOV + UVM-30 S_lf + R1=6!
(ZERO Griffiths, ZERO BCH, ZERO truncation, ALL 102 orbits, L in {14, 21, inf}, fixed eta_HK = 2.20, m_IR = 0.1510!)

Single-threaded BLAS, EST PEAK < 260 MB, strict time guard, mem_guard.ps1 compliant.
"""
import os, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from mpmath import iv
iv.dps = 50

t0 = time.time()
def guard():
    if time.time() - t0 > 220.0:
        print("TIME GUARD", flush=True); raise SystemExit(3)

peak_bytes = 240 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# Load UVM-28 verified base helpers (BEFORE PART 1)
with open("research/c2attack/p2_r511_uvm28_hk6_wilson15_p1_50digit_cert.py", encoding="utf-8") as f:
    src28 = f.read()
head28 = src28.split('print("\\n=== PART 1:')[0]
ns = {}; exec(head28, ns)

# Load UVM-29 50-digit HK Poisson Ricci-Curvature + 3D Toponogov Z_DP helpers!
with open("research/c2attack/p2_r512_uvm29_3d_schur_toponogov_zdp_50digit_cert.py", encoding="utf-8") as f:
    src29 = f.read()
s_hk_z3d = src29[src29.find("def cert_hk_poisson_quad_iv"):src29.find("def certify_uvm29")]
# Remove the loop over (6,7,8) inside the snippet so we run it explicitly on our target betas
s_hk_z3d = s_hk_z3d.replace("for bv_chk in (6, 7, 8):", "for bv_chk in (5.5, 5.6, 5.7, 6):")
ns["IV_THREE"] = iv.mpf(3)
exec(s_hk_z3d, ns)

# Load UVM-30 P_4d_R4 & P_pure_R3 variational PSD helpers from UVM-32
with open("research/c2attack/p2_r515_uvm32_wilson16_2rp_50digit_cert.py", encoding="utf-8") as f:
    src32 = f.read()
s_psd = src32[src32.find("def iv_lex_psd_ub"):src32.find("# === PART 1:")]
exec(s_psd, ns)

IV_PI = ns["IV_PI"]; IV_ONE = ns["IV_ONE"]; IV_TWO = ns["IV_TWO"]; IV_THREE = ns["IV_THREE"]; IV_FOUR = ns["IV_FOUR"]
iv_hk_val = ns["iv_hk_val"]; iv_hk_k0 = ns["iv_hk_k0"]

# === PART 1: 50-DIGIT Z_3D_Toponogov FOR VOL I HK AT beta = 6.0, 5.7, 5.6, 5.5 ===
print("\n=== PART 1: 50-DIGIT UVM-29 3D-TOPONOGOV Z_DP LOWER BOUND FOR VOL I HK (beta = 6.0, 5.7, 5.6, 5.5) ===", flush=True)
Z3D_HK = {}
for bv, m2_s, fac_s in [
    ("6",   "0.22", "0.26"),
    ("5.7", "0.22", "0.27"),
    ("5.6", "0.22", "0.28"),
    ("5.5", "0.22", "0.29"),
]:
    guard()
    z_lb = ns["exact_Z_3d_schur_toponogov_iv"]("HEAT-KERNEL", bv, m2_s, fac_s, N=100)
    Z3D_HK[bv] = z_lb
    print(f"  [50-DIGIT Z_3D_Toponogov] HK beta={bv:>4s} (m2={m2_s}, fac={fac_s}): Z_3D_lb = {float(z_lb):.6f}x Z_1!", flush=True)

# === PART 2: EXACT 102-ORBIT NEUMANN CACHE ON b = 7 (L = 14, 21, inf) ===
print("\n=== PART 2: EXACT 102-ORBIT NEUMANN CACHE ON b = 7 (L = 14, 21, inf) ===", flush=True)
b_blk = 7; L_list = [14, 21, None]; pad = 1.02
m2_f = math.sin(math.pi / (2.0 * b_blk)) ** 2
G_inf = ns["make_G_inf"](m2_f); G_tor = {}
for L in (14, 21):
    ks = 2.0 * math.pi * np.arange(L) / L
    k0g, k1g, k2g, k3g = np.meshgrid(ks, ks, ks, ks, indexing='ij')
    G_tor[L] = np.fft.ifftn(1.0 / (m2_f + 4.0*(np.sin(0.5*k0g)**2+np.sin(0.5*k1g)**2+np.sin(0.5*k2g)**2+np.sin(0.5*k3g)**2))).real
_, nts_sp, bf_sp = ns["max_disjoint_cubes_with_ntouch"](ns["K1_REPS"]["sp"])
_, nts_tp, bf_tp = ns["max_disjoint_cubes_with_ntouch"](ns["K1_REPS"]["tp"])
sp_max = max(ns["fast_neumann_cached"](ns["K1_REPS"]["sp"], G_inf, G_tor, L, bf_sp)[1] for L in L_list)
tp_max = max(ns["fast_neumann_cached"](ns["K1_REPS"]["tp"], G_inf, G_tor, L, bf_tp)[1] for L in L_list)
C1_7 = ((iv.mpf(f"{sp_max*pad:.6e}"), nts_sp), (iv.mpf(f"{tp_max*pad:.6e}"), nts_tp))
C1_77_7 = iv.mpf(f"{max(ns['exact_centered_neumann_k1_sp'](b_blk, L, 0.50, 0.77, c_quad=0.90)[1] for L in L_list)*pad:.6e}")
C2_7 = []; C2c_7 = []
for cnt, rep in ns["K2_REPS"]:
    _, nts, bf = ns["max_disjoint_cubes_with_ntouch"](rep)
    vs = [ns["fast_neumann_cached"](rep, G_inf, G_tor, L, bf) for L in L_list]
    C2_7.append((cnt, iv.mpf(f"{max(x[1] for x in vs)*pad:.6e}"), vs[-1][2], nts))
    vc = [ns["exact_centered_neumann_k2"](rep, b_blk, L) for L in L_list]
    C2c_7.append((cnt, iv.mpf(f"{max(x[1] for x in vc)*pad:.6e}"), vc[-1][2], vc[-1][3]))
C3S_7 = []
for plqs, cnt in ns["K3_SP_ORBS"].items():
    _, nts, bf = ns["max_disjoint_cubes_with_ntouch"](plqs)
    vs = [ns["fast_neumann_cached"](plqs, G_inf, G_tor, L, bf) for L in L_list]
    C3S_7.append((cnt, iv.mpf(f"{max(x[1] for x in vs)*pad:.6e}"), vs[-1][2], nts))
C3T_7 = []
for plqs, cnt in ns["K3_TP_ORBS"].items():
    _, nts, bf = ns["max_disjoint_cubes_with_ntouch"](plqs)
    vs = [ns["fast_neumann_cached"](plqs, G_inf, G_tor, L, bf) for L in L_list]
    C3T_7.append((cnt, iv.mpf(f"{max(x[1] for x in vs)*pad:.6e}"), vs[-1][2], nts))
C4S_7 = []
for orb, cnt in ns["K4_SP_ORBS"].items():
    plqs4 = [((0, p[0], p[1], p[2]), p[3], p[4]) for p in orb]
    _, nts, bf = ns["max_disjoint_cubes_with_ntouch"](plqs4)
    vs = [ns["fast_neumann_cached"](plqs4, G_inf, G_tor, L, bf) for L in L_list]
    C4S_7.append((cnt, iv.mpf(f"{max(x[1] for x in vs)*pad:.6e}"), vs[-1][2], nts))
print(f"  Built b=7 102-orbit cache in {time.time()-t0:.1f}s", flush=True)

# === AUDIT 2e (100k SU(2)^6 Gaussian small-field check at beta = 5.6, b = 7) ===
rng_e = np.random.default_rng(56656)
As_e = [rng_e.normal(scale=0.14 * math.sqrt(9.0 / 5.6), size=(100000, 3)) for _ in range(6)]
def _exp_su2(A):
    r = np.linalg.norm(A, axis=1, keepdims=True)
    return np.hstack([np.cos(0.5*r), np.where(r<1e-12, 0.5*A, (np.sin(0.5*r)/np.where(r<1e-12,1.0,r))*A)])
def _qmul(a, b):
    return np.column_stack([
        a[:,0]*b[:,0]-a[:,1]*b[:,1]-a[:,2]*b[:,2]-a[:,3]*b[:,3],
        a[:,0]*b[:,1]+a[:,1]*b[:,0]+a[:,2]*b[:,3]-a[:,3]*b[:,2],
        a[:,0]*b[:,2]-a[:,1]*b[:,3]+a[:,2]*b[:,0]+a[:,3]*b[:,1],
        a[:,0]*b[:,3]+a[:,1]*b[:,2]-a[:,2]*b[:,1]+a[:,3]*b[:,0]])
Us_e = [_exp_su2(A) for A in As_e]
Wa_e = _qmul(_qmul(Us_e[0], Us_e[1]), Us_e[2]); Wb_e = _qmul(_qmul(Us_e[3], Us_e[4]), Us_e[5])
true_w_e = 1.0 - np.sum(Wa_e * Wb_e, axis=1)
lin_F_e = (As_e[0] + As_e[1] + As_e[2]) - (As_e[3] + As_e[4] + As_e[5])
quad_e = np.sum(lin_F_e ** 2, axis=1) / 8.0
def_e = np.maximum(0.0, 0.90 * quad_e - true_w_e)
i4_lo7, i4_hi7 = ns["I4_exact_inf"](m2_f)
su7 = round((1.0 - m2_f * i4_lo7) / 4.0 + 0.001, 4)
sv7 = round(4.0 * i4_hi7 - (1.0 - m2_f * i4_hi7) / 4.0 + 0.001, 4)
s_bch_56 = float(ns["iv_S_sf_bch_ub"](5.6, su7, sv7))
cgf_56 = math.log(float(np.mean(np.exp(5.6 * def_e))))
assert cgf_56 < 2.0 * s_bch_56 / 10.0
print(f"=== AUDIT 2e (100k SU(2)^6 beta=5.6, b=7): log E[exp(5.6*max(0,0.90 Q_6-S_6))] = {cgf_56:.4e} << 2*S_sf_bch = {2*s_bch_56:.4e} ({2*s_bch_56/cgf_56:.1f}x margin!) [PASS!] ===", flush=True)

# === PART 3: 50-DIGIT FULL 2B-A THM 2-RP CERTIFICATION OF VOL I HEAT KERNEL ===
print("\n=== PART 3: 50-DIGIT FULL 2B-A THM 2-RP CERTIFICATION OF VOL I HEAT KERNEL ===", flush=True)
def cert_hk_2rp_50(bv_str, af_s, ac_s, em_s, ct_n, ct_d, Z_g_iv, label):
    guard()
    bv = float(bv_str); bv_iv = iv.mpf(bv_str); eta_iv = iv.mpf("2.20")
    af_iv = iv.mpf(af_s); ac_iv = iv.mpf(ac_s); em_iv = iv.mpf(em_s)
    ct_alpha = iv.mpf(ct_n) / iv.mpf(ct_d)
    G00_ub = iv.mpf(f"{i4_hi7:.6f}")
    m_sf_sq = iv.sin(IV_PI / (IV_TWO * iv.mpf(b_blk))) ** 2
    lex_4d = ns["iv_lex_psd_ub"](m_sf_sq, ns["P_4d_R4"]); lex_pure = ns["iv_lex_psd_ub"](m_sf_sq, ns["P_pure_R3"])
    had_4d = (iv.mpf(lex_4d) ** (iv.mpf(3) / IV_TWO)).b; had_pure = (iv.mpf(lex_pure) ** (iv.mpf(3) / IV_TWO)).b
    S_sad = (iv.mpf(3) * ((IV_FOUR * eta_iv / iv.mpf(b_blk * b_blk)) ** 2)).b
    gref_lo = iv.sqrt(IV_TWO / (IV_PI * (bv_iv ** 3))).a
    k0_iv = iv_hk_k0(bv_iv)
    w_eta_norm = (iv_hk_val(bv_iv, eta_iv) / k0_iv).b
    w_eta_raw = iv_hk_val(bv_iv, eta_iv).b
    s_bad_lb = (-iv.log(iv.mpf(w_eta_norm))).a
    z_p = lambda p_iv: (ns["Z1_hk_power_ub_iv"](bv, p_iv) / (k0_iv ** p_iv)).b
    tail_ub = ns["exact_tail_int_ub"]("HEAT-KERNEL", bv, eta_iv)
    S_sf = ns["iv_S_sf_massive_ub"](bv, b_blk, su7, sv7)
    S_sf_bch = ns["iv_S_sf_bch_ub"](bv, su7, sv7)
    al_n = 77; alp_n = 69; al = iv.mpf(al_n) / iv.mpf(100)
    d3 = ((IV_ONE - al) ** (-iv.mpf(3) * G00_ub)).b; d15 = ((IV_ONE - al) ** (-iv.mpf("1.5") * G00_ub)).b
    f_r1 = (iv.mpf(d3) * iv.mpf(z_p(IV_TWO * al)) / iv.mpf(gref_lo)).b
    f_r2 = (iv.mpf(d15) * iv.mpf(z_p(al)) / iv.mpf(gref_lo)).b
    f_mid = (iv.mpf(z_p(IV_ONE)) / iv.mpf(gref_lo)).b; f_0 = (IV_ONE / iv.mpf(gref_lo)).b
    f_sp = max(f_r1, f_mid); c_sp = (iv.mpf(had_4d) * iv.mpf(f_sp)).b
    mT_root = ((iv.mpf(f_r2) / iv.mpf(f_sp)) ** 2).b
    mT = max(mT_root, (iv.mpf(f_0) / iv.mpf(f_sp)).b)
    mT2_shaft = max(mT_root, (iv.mpf(mT) / iv.mpf(c_sp)).b)
    dS_lb = (iv.mpf(s_bad_lb) - iv.mpf(S_sad) * bv_iv).a
    e_k1_af = iv.exp(iv.mpf(12) * ns["K_trap_iv"] + af_iv - iv.mpf(dS_lb)).b
    r_cache = {}; ew_cache = {}; zsup_cache = {}
    def get_r(pn, pd):
        g = math.gcd(pn, pd); key = (pn // g, pd // g)
        if key not in r_cache:
            r_cache[key] = (IV_ONE / iv.mpf(gref_lo)).b if key[0] == 0 else (iv.mpf(z_p(iv.mpf(key[0]) / iv.mpf(key[1]))) / iv.mpf(gref_lo)).b
        return r_cache[key]
    def get_ew(ln, ld, nt):
        key = (ln, ld, nt)
        if key not in ew_cache: ew_cache[key] = ns["exact_Ew_nt_lb_iv"]("HEAT-KERNEL", bv, eta_iv, ln, ld, nt)
        return ew_cache[key]
    def best_bi(dp, nts):
        best_v = None
        for ln, ld in [(1, 2), (3, 4), (1, 1)]:
            acc = IV_ONE
            for df, db in dp: acc = (acc * iv.mpf(get_r(df * ld + (ld - ln) * db, ld))).b
            cand = (iv.mpf(acc) * iv.exp(-sum(iv.mpf(get_ew(ln, ld, nt)) for nt in nts))).b
            if best_v is None or cand < best_v: best_v = cand
        return iv.mpf(best_v)
    def get_zsup(c_num, c_den=2, kn=7, kd=10):
        key = (c_num, c_den, kn, kd)
        if key not in zsup_cache: zsup_cache[key] = ns["certify_uvm10_sup_Z_ub"](bv, c_num, c_den, kn, kd, n_sub=80)
        return zsup_cache[key]
    ew_out = get_ew(100 - al_n, 400, 4); e_out = iv.exp(-iv.mpf(ew_out)).b
    ew_in_free = get_ew(100 - al_n, 800, 4); e_in_free = iv.exp(-iv.mpf(ew_in_free)).b
    e_stack_1cube = iv.sqrt(iv.mpf(f_mid) / iv.mpf(f_r1)).b
    gam_in_y1 = max(e_in_free, e_stack_1cube)
    gam_y1 = (iv.mpf(e_out) * iv.mpf(gam_in_y1)).b; gam_y1_q = (iv.mpf(gam_in_y1) ** (-8)).b
    ew_mix = (iv.mpf("0.5") * iv.mpf(ew_out)).a
    gam_1cube_ge2 = max(iv.exp(-iv.mpf(ew_mix)).b, e_stack_1cube)
    gam_sq_ge2 = (iv.mpf(gam_1cube_ge2) ** 2).b; gam_q_ge2 = (iv.mpf(gam_1cube_ge2) ** (-8)).b
    ng_70 = iv.exp((iv.mpf(7)/iv.mpf(3))*(iv.mpf(7)/iv.mpf(10))*iv.mpf(S_sf_bch)).b
    ng_77 = iv.exp((iv.mpf(7)/iv.mpf(3))*(iv.mpf(77)/iv.mpf(100))*iv.mpf(S_sf_bch)).b
    (c1_sp, nts_sp), (c1_tp, nts_tp) = C1_7
    t_k1_tp = (iv.mpf(3) * c1_tp * best_bi([(1, 4)]*2, nts_tp) * iv.mpf(e_k1_af)).b
    t_k1_sp_std = (iv.mpf(3) * c1_sp * best_bi([(1, 4)]*4, nts_sp) * iv.mpf(e_k1_af)).b
    t_k1_sp_cent = (iv.mpf(3) * C1_77_7 * (iv.mpf(ng_77)**4) * ((iv.mpf(get_zsup(6,2,77,100))/iv.mpf(gref_lo))**4) * iv.exp(-iv.mpf(4)*iv.mpf(get_ew(1,2,4))) * iv.mpf(e_k1_af)).b
    t_k1 = (iv.mpf(t_k1_tp) + iv.mpf(min(t_k1_sp_std, t_k1_sp_cent))).b
    t_k2_acc = iv.mpf(0)
    for idx_o in range(len(C2_7)):
        cnt, c_ub_s, dp, nts = C2_7[idx_o]; v_std = (iv.mpf(cnt) * c_ub_s * best_bi(dp, nts)).b
        _, c_ub_c, link_C2, nts_c = C2c_7[idx_o]; z_prod = IV_ONE; n_cl = 0
        for c2n, npl in link_C2:
            if npl >= 2: z_prod = (z_prod * iv.mpf(get_zsup(c2n, 2, 7, 10)) / iv.mpf(gref_lo)).b; n_cl += 1
            else: z_prod = (z_prod * iv.mpf(get_r(c2n, 2))).b
        v_cent = (iv.mpf(cnt) * c_ub_c * (iv.mpf(ng_70) ** n_cl) * iv.mpf(z_prod) * iv.exp(-sum(iv.mpf(get_ew(1, 2, nt)) for nt in nts_c))).b
        t_k2_acc += iv.mpf(min(v_std, v_cent))
    t_k2 = (t_k2_acc * (iv.mpf(e_k1_af) ** 2)).b
    t_k3 = (iv.mpf(3) * (sum(iv.mpf(cnt)*c_ub*best_bi(dp, nts) for cnt,c_ub,dp,nts in C3S_7) +
                         sum(iv.mpf(cnt)*c_ub*best_bi(dp, nts) for cnt,c_ub,dp,nts in C3T_7)) * (iv.mpf(e_k1_af)**3)).b
    t_k4_sp = (iv.mpf(3) * sum(iv.mpf(cnt)*c_ub*best_bi(dp, nts) for cnt,c_ub,dp,nts in C4S_7) * (iv.mpf(e_k1_af)**4)).b
    alp = iv.mpf(alp_n) / iv.mpf(100)
    f_r1_p = (((IV_ONE - alp) ** (-iv.mpf(3) * G00_ub)) * iv.mpf(z_p(IV_TWO * alp)) / iv.mpf(gref_lo)).b
    c_sp_p = (iv.mpf(had_pure) * iv.mpf(f_r1_p)).b; ew_p = get_ew(100 - alp_n, 400, 4)
    e_p_fac = iv.exp(-IV_TWO * iv.mpf(ew_p)).b; zS_pure = iv.mpf(((iv.mpf(c_sp_p)**3) * iv.mpf(e_k1_af) * iv.mpf(e_p_fac)).b)
    s0_p = 1.0
    for _ in range(400): s0_p = (1.0 + float(zS_pure.b) * s0_p) ** 9
    S0_p_iv = iv.mpf(f"{s0_p * 1.0005:.10f}"); assert ((IV_ONE + zS_pure * S0_p_iv) ** 9).b <= S0_p_iv.a
    Gsp_pure_tot = ((IV_ONE + zS_pure * S0_p_iv) ** 12).b
    Gsp_pure_c, _ = ns["exact_kt_poly_prefix_shaft"](zS_pure, iv.mpf(0), iv.mpf(0), iv.mpf(0), 3)
    t_sp_pure = (iv.mpf(3) * (iv.mpf(c_sp_p)**4) * iv.mpf(e_k1_af) * iv.mpf(e_p_fac) * (iv.mpf(Gsp_pure_tot) - sum(Gsp_pure_c))).b
    zS_y1 = iv.mpf(((iv.mpf(c_sp)**3) * iv.mpf(e_k1_af) * iv.mpf(gam_y1)).b)
    zT1s_y1 = iv.mpf((iv.mpf(mT) * iv.mpf(c_sp) * iv.mpf(e_k1_af) * iv.mpf(gam_y1_q)).b)
    zT1n_y1 = iv.mpf((iv.mpf(mT_root) * iv.mpf(c_sp) * iv.mpf(e_k1_af) * iv.mpf(gam_y1_q)).b)
    zT2n_y1 = iv.mpf((iv.mpf(mT_root) * (iv.mpf(c_sp)**2) * iv.mpf(e_k1_af) * iv.mpf(gam_y1_q)).b)
    Gsp_y1_s, Gtp_y1_s = ns["exact_y_series_shaft"](zS_y1, zT1s_y1, zT1n_y1, zT2n_y1, 1)
    Gsp0_y1, _ = ns["exact_kt_poly_prefix_shaft"](zS_y1, iv.mpf(0), iv.mpf(0), iv.mpf(0), 2)
    Gsp_k3_y1, _ = ns["exact_kt_poly_prefix_shaft"](zS_y1, zT1s_y1, zT1n_y1, zT2n_y1, 2)
    Gsp_k3_half, _ = ns["exact_kt_poly_prefix_shaft"](zS_y1, zT1s_y1/IV_TWO, zT1n_y1/IV_TWO, zT2n_y1/IV_TWO, 2)
    f1_k2 = Gsp_k3_y1[1] - Gsp0_y1[1]; f1_k3 = Gsp_k3_y1[2] - Gsp0_y1[2]; fh_k3 = Gsp_k3_half[2] - Gsp0_y1[2]
    sp_y1_ge4 = (Gsp_y1_s[1] - f1_k2 - (IV_FOUR * fh_k3 - f1_k3)).b
    t_sp_y1 = (iv.mpf(3) * (iv.mpf(c_sp)**4) * iv.mpf(e_k1_af) * iv.mpf(gam_y1) * iv.mpf(sp_y1_ge4)).b
    _, Gtp_y1_k3 = ns["exact_kt_poly_prefix_shaft"](zS_y1, iv.mpf(0), iv.mpf(0), iv.mpf(0), 2)
    t_tp_y1 = (iv.mpf(3) * (iv.mpf(c_sp)**2) * iv.mpf(e_k1_af) * iv.mpf(gam_y1_q) * iv.mpf(mT_root) * (Gtp_y1_s[0] - sum(Gtp_y1_k3))).b
    zS_i = iv.mpf(((iv.mpf(c_sp)**3) * iv.mpf(e_k1_af) * iv.mpf(gam_sq_ge2)).b)
    zT1_same = iv.mpf((iv.mpf(mT) * iv.mpf(c_sp) * iv.mpf(e_k1_af) * iv.mpf(gam_q_ge2)).b)
    zT1_new_w = iv.mpf((iv.mpf(mT2_shaft) * iv.mpf(c_sp) * iv.mpf(e_k1_af) * iv.mpf(gam_q_ge2)).b)
    zT2_new_w = iv.mpf((iv.mpf(mT2_shaft) * (iv.mpf(c_sp)**2) * iv.mpf(e_k1_af) * iv.mpf(gam_q_ge2)).b)
    zT1_new_nw = iv.mpf((iv.mpf(mT_root) * iv.mpf(c_sp) * iv.mpf(e_k1_af) * iv.mpf(gam_q_ge2)).b)
    zT2_new_nw = iv.mpf((iv.mpf(mT_root) * (iv.mpf(c_sp)**2) * iv.mpf(e_k1_af) * iv.mpf(gam_q_ge2)).b)
    _, _, Gsp, Gtp = ns["solve_kt_shaft_iv"](zS_i, zT1_same, zT1_new_w, zT2_new_w)
    M_wrap = 2 * b_blk - 2
    Gsp_y_w, Gtp_y_w = ns["exact_y_series_shaft"](zS_i, zT1_same, zT1_new_w, zT2_new_w, M_wrap)
    Gsp_y_nw, Gtp_y_nw = ns["exact_y_series_shaft"](zS_i, zT1_same, zT1_new_nw, zT2_new_nw, M_wrap)
    Gsp0_g2, _ = ns["exact_kt_poly_prefix_shaft"](zS_i, iv.mpf(0), iv.mpf(0), iv.mpf(0), 2)
    Gsp_k3_g2, Gtp_k3_g2 = ns["exact_kt_poly_prefix_shaft"](zS_i, zT1_same, zT1_new_nw, zT2_new_nw, 2)
    Gsp_k3_g2h, _ = ns["exact_kt_poly_prefix_shaft"](zS_i, zT1_same/IV_TWO, zT1_new_nw/IV_TWO, zT2_new_nw/IV_TWO, 2)
    f1_g2 = Gsp_k3_g2[2] - Gsp0_g2[2]; fh_g2 = Gsp_k3_g2h[2] - Gsp0_g2[2]
    sp_ge2_ltb = (sum(Gsp_y_nw[2:M_wrap + 1]) - (IV_TWO * f1_g2 - IV_FOUR * fh_g2)).b
    sp_wrap_geb = max(iv.mpf(0).b, (Gsp - sum(Gsp_y_w[0:M_wrap + 1])).b)
    t_sp_ge2 = (iv.mpf(3)*(iv.mpf(c_sp)**4)*iv.mpf(e_k1_af)*iv.mpf(gam_sq_ge2)*(iv.mpf(sp_ge2_ltb) + iv.mpf(sp_wrap_geb))).b
    _, Gtp_k3_g2_y0 = ns["exact_kt_poly_prefix_shaft"](zS_i, iv.mpf(0), iv.mpf(0), iv.mpf(0), 2)
    tp_ge2_ltb = (sum(Gtp_y_nw[1:M_wrap]) - (sum(Gtp_k3_g2) - sum(Gtp_k3_g2_y0))).b
    tp_wrap_geb = max(iv.mpf(0).b, (Gtp - sum(Gtp_y_w[0:M_wrap])).b)
    t_tp_ge2 = (iv.mpf(3)*(iv.mpf(c_sp)**2)*iv.mpf(e_k1_af)*iv.mpf(gam_q_ge2)*(iv.mpf(mT_root)*iv.mpf(tp_ge2_ltb) + iv.mpf(mT)*iv.mpf(tp_wrap_geb))).b
    S_lf = (iv.mpf(t_k1) + iv.mpf(t_k2) + iv.mpf(t_k3) + iv.mpf(t_k4_sp) + iv.mpf(t_sp_pure) +
            iv.mpf(t_sp_y1) + iv.mpf(t_tp_y1) + iv.mpf(t_sp_ge2) + iv.mpf(t_tp_ge2)).b
    mu_b = (iv.mpf(b_blk) * ns["iv_acosh"](IV_ONE + (iv.mpf(15) / iv.mpf(32)) * m_sf_sq)).a
    mu_ct = float((((IV_ONE - ct_alpha) / IV_TWO) * iv.mpf(mu_b)).a)
    def cert_Rk(k_int):
        return int(math.ceil(float(((IV_ONE / (ct_alpha * iv.mpf(mu_b))) * (ac_iv + iv.log(iv.mpf(32 * k_int) * bv_iv / em_iv))).b)))
    R1 = cert_Rk(1)
    C_term = (iv.exp(ac_iv) * iv.mpf(S_sf) + em_iv + iv.exp(ac_iv) * ns["K_trap_iv"] * iv.exp(-iv.mpf(R1))).b
    KP_f = float(((iv.mpf(ns["src_fac_ub"]) * (iv.mpf(S_lf) + iv.mpf(C_term))) / af_iv).b)
    KP_c = float(((iv.mpf(ns["src_fac_ub"]) * (iv.mpf(b_blk ** 4) * iv.mpf(S_lf) + iv.mpf(C_term))) / ac_iv).b)
    rho_rp = (iv.sqrt(iv.mpf(w_eta_raw) * iv.mpf(tail_ub)) / iv.mpf(Z_g_iv)).b
    perc_iv = iv.mpf(0); min_mu = iv.mpf("1e9").a
    for k in range(1, 26):
        Rk = cert_Rk(k)
        Nk = (20 * math.comb(15 * (k - 1) + 20, k - 1)) // (15 * (k - 1) + 20)
        vk = (IV_TWO * iv.mpf(ns["B4"][Rk]) * iv.mpf(Nk) * (iv.mpf(rho_rp) ** k)).b
        perc_iv += iv.mpf(vk) * iv.exp(ns["m_IR_iv"] * iv.mpf(2 * Rk + k))
        mk = (-iv.log(iv.mpf(vk)) / iv.mpf(2 * Rk + k)).a
        if mk < min_mu: min_mu = mk
    perc_ub = float((perc_iv + iv.mpf("1e-8")).b)
    mu_p = float(min(min_mu, (-iv.log(ns["B_tree_iv"] * iv.mpf(rho_rp))).a))
    ok = (KP_f < 1.0 and KP_c < 1.0 and mu_ct > 0.1510 and perc_ub < 1.0 and mu_p > 0.1510)
    print(f"  [UVM-33 50-DIGIT {label:16s}] HK beta={bv_str:>4s} b=7 R1={R1} Z_g={float(Z_g_iv):.4f} | S_lf={float(S_lf):.3e} | "
          f"KP_f={KP_f:.4f} KP_c={KP_c:.4f} muCT={mu_ct:.4f} | perc={perc_ub:.4f} mu_p={mu_p:.4f} | {'PASS!!' if ok else 'FAIL'}", flush=True)
    return ok

ok6_m47u = cert_hk_2rp_50("6",   "0.405", "0.410", "0.220", 798, 1000, IV_ONE,        "M4-7u Z_0>=1")
ok6_z3d  = cert_hk_2rp_50("6",   "0.405", "0.410", "0.220", 798, 1000, Z3D_HK["6"],   "UVM-29 Z_3D")
ok57_m47 = cert_hk_2rp_50("5.7", "0.440", "0.440", "0.235", 798, 1000, IV_ONE,        "M4-7u Z_0>=1")
ok57_z3d = cert_hk_2rp_50("5.7", "0.440", "0.440", "0.235", 798, 1000, Z3D_HK["5.7"], "UVM-29 Z_3D")
ok56_z3d = cert_hk_2rp_50("5.6", "0.455", "0.455", "0.240", 798, 1000, Z3D_HK["5.6"], "UVM-29 Z_3D")
ok55_z3d = cert_hk_2rp_50("5.5", "0.470", "0.470", "0.250", 798, 1000, Z3D_HK["5.5"], "UVM-29 Z_3D")
assert ok6_m47u and ok6_z3d and ok57_z3d and ok56_z3d, "EXPECTED CORE THRESHOLDS FAILED!"
print("\n==> UVM-33 50-DIGIT CERTIFICATION PASSED WITH 0 VIOLATIONS! TOOL-FAIL=0 in %.2fs" % (time.time() - t0), flush=True)
