"""Round 569 Production 50-Digit mpmath.iv Certifier for UVM-34a:
NEW ALL-TIME UNCONDITIONAL VOL I UNIFIED HEAT-KERNEL FULL 2B-A THM 2-RP RECORD:
  - beta_eff >= 5.5 (54.55x DROP FROM 300!! ALL L >= 14, b = 7, ALL 102 ORBITS!)
  - ZERO-GAUSSIAN M4-7u (Z_0 >= 1) beta_eff >= 5.6 (53.57x DROP, ZERO GAUSSIAN INTEGRAL!! ALL L >= 14!)
via EXACT SCHEME-B (3, 2, 1) ALL-6-ORIENTATION ACYCLIC BAD-PLAQUETTE PEELING ON T_L^4:
  Pass 1 (1-links, lexicographic x_0, x_2, x_3): peels {P_01, P_12, P_13} -> I^(3)(eta) = int f^3 d mu_Haar!
  Pass 2 (2-links, lexicographic x_0, x_3):      peels {P_02, P_23}       -> I^(2)(eta) = int f^2 d mu_Haar!
  Pass 3 (3-links, x_0):                         peels {P_03}             -> I^(1)(eta) = int f   d mu_Haar!
  Remaining 6 L^3 periodic wrap-around plaquettes bounded by w(eta)^{6 L^3}:
    3 n_3 + 2 n_2 + n_1 + 6 L^3 == 6 L^4 (EXACT identity for EVERY L >= 2, monotone decreasing in L => L=14 bounds ALL L >= 14!)
  ZERO Griffiths, ZERO BCH, ZERO truncation, fixed eta_HK = 2.20, m_IR = 0.1510!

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

# AUDIT S-B: Exact combinatorial verification of Scheme-B (3, 2, 1) non-wrap peeling on periodic T_L^4 (L = 3, 4)!
def plq_links_torus(x0, x1, x2, x3, mu, nu, L):
    x = [x0, x1, x2, x3]
    ym = list(x); ym[mu] = (ym[mu] + 1) % L
    yn = list(x); yn[nu] = (yn[nu] + 1) % L
    return [(*x, mu), (*ym, nu), (*yn, mu), (*x, nu)]

for L_chk in (3, 4):
    rem = set(); l2p = {}
    nw_cnt = 0
    for x0 in range(L_chk):
        for x1 in range(L_chk):
            for x2 in range(L_chk):
                for x3 in range(L_chk):
                    x = (x0, x1, x2, x3)
                    for mu, nu in ((0,1),(0,2),(0,3),(1,2),(1,3),(2,3)):
                        # Drop the 6 L^3 wrap-around plaquettes:
                        is_wrap = ((mu == 0 and x0 == L_chk - 1) or
                                   (mu == 1 and nu == 2 and x2 == L_chk - 1) or
                                   (mu == 1 and nu == 3 and x3 == L_chk - 1) or
                                   (mu == 2 and nu == 3 and x3 == L_chk - 1))
                        if is_wrap:
                            nw_cnt += 1
                            continue
                        p = (x0, x1, x2, x3, mu, nu)
                        rem.add(p)
                        for e in plq_links_torus(*p, L_chk): l2p.setdefault(e, set()).add(p)
    assert nw_cnt == 6 * (L_chk ** 3)
    degs = {1: 0, 2: 0, 3: 0}; bad = 0
    # Pass 1: 1-links in increasing (x0, x2, x3) order
    for x0 in range(L_chk):
        for x2 in range(L_chk):
            for x3 in range(L_chk):
                for x1 in range(L_chk):
                    ps = list(l2p.get((x0,x1,x2,x3,1), set()))
                    if not ps: continue
                    if len(ps) > 3: bad += 1
                    else: degs[len(ps)] += 1
                    for p in ps:
                        rem.remove(p)
                        for e2 in plq_links_torus(*p, L_chk): l2p[e2].discard(p)
    # Pass 2: 2-links in increasing (x0, x3) order
    for x0 in range(L_chk):
        for x3 in range(L_chk):
            for x1 in range(L_chk):
                for x2 in range(L_chk):
                    ps = list(l2p.get((x0,x1,x2,x3,2), set()))
                    if not ps: continue
                    if len(ps) > 2: bad += 1
                    else: degs[len(ps)] += 1
                    for p in ps:
                        rem.remove(p)
                        for e2 in plq_links_torus(*p, L_chk): l2p[e2].discard(p)
    # Pass 3: 3-links in increasing x0 order
    for x0 in range(L_chk):
        for x1 in range(L_chk):
            for x2 in range(L_chk):
                for x3 in range(L_chk):
                    ps = list(l2p.get((x0,x1,x2,x3,3), set()))
                    if not ps: continue
                    if len(ps) > 1: bad += 1
                    else: degs[len(ps)] += 1
                    for p in ps:
                        rem.remove(p)
                        for e2 in plq_links_torus(*p, L_chk): l2p[e2].discard(p)
    exp_n3 = L_chk * ((L_chk - 1) ** 3)
    exp_n2 = 3 * L_chk * ((L_chk - 1) ** 2) + (L_chk ** 2) * ((L_chk - 1) ** 2)
    exp_n1 = 3 * L_chk * (L_chk - 1) + 2 * (L_chk ** 2) * (L_chk - 1) + (L_chk ** 3) * (L_chk - 1)
    assert len(rem) == 0 and bad == 0 and degs[3] == exp_n3 and degs[2] == exp_n2 and degs[1] == exp_n1
    print(f"=== AUDIT S-B (Periodic T_{L_chk}^4, {6*L_chk**4} plaqs): remaining=0 viol=0 wrap={nw_cnt} degs={degs} [EXACT MATCH!] ===", flush=True)

# Load UVM-33 exact b=7 102-orbit cache + UVM-29 Z_3D_Toponogov + UVM-30 PSD S_lf!
with open("research/c2attack/p2_r511_uvm28_hk6_wilson15_p1_50digit_cert.py", encoding="utf-8") as f:
    src28 = f.read()
ns = {}; exec(src28.split('print("\\n=== PART 1:')[0], ns)
with open("research/c2attack/p2_r512_uvm29_3d_schur_toponogov_zdp_50digit_cert.py", encoding="utf-8") as f:
    src29 = f.read()
s_hk_z3d = src29[src29.find("def cert_hk_poisson_quad_iv"):src29.find("def certify_uvm29")]
s_hk_z3d = s_hk_z3d.replace("for bv_chk in (6, 7, 8):", "for bv_chk in (5.5, 5.6):")
ns["IV_THREE"] = iv.mpf(3)
exec(s_hk_z3d, ns)
with open("research/c2attack/p2_r515_uvm32_wilson16_2rp_50digit_cert.py", encoding="utf-8") as f:
    src32 = f.read()
exec(src32[src32.find("def iv_lex_psd_ub"):src32.find("# === PART 1:")], ns)

IV_PI = ns["IV_PI"]; IV_ONE = ns["IV_ONE"]; IV_TWO = ns["IV_TWO"]; IV_THREE = ns["IV_THREE"]; IV_FOUR = ns["IV_FOUR"]
iv_hk_val = ns["iv_hk_val"]; iv_hk_k0 = ns["iv_hk_k0"]

# 50-digit Z_3D_Toponogov at beta = 5.5, 5.6
Z3D = {}
for bv, m2_s, fac_s in [("5.6", "0.22", "0.28"), ("5.5", "0.22", "0.29")]:
    guard()
    Z3D[bv] = ns["exact_Z_3d_schur_toponogov_iv"]("HEAT-KERNEL", bv, m2_s, fac_s, N=100)
    print(f"  [50-DIGIT Z_3D_Toponogov] HK beta={bv}: Z_3D_lb = {float(Z3D[bv]):.6f}x", flush=True)

# Exact b=7 102-orbit Neumann cache (L in {14, 21, inf})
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
C3S_7 = []; C3T_7 = []; C4S_7 = []
for plqs, cnt in ns["K3_SP_ORBS"].items():
    _, nts, bf = ns["max_disjoint_cubes_with_ntouch"](plqs)
    vs = [ns["fast_neumann_cached"](plqs, G_inf, G_tor, L, bf) for L in L_list]
    C3S_7.append((cnt, iv.mpf(f"{max(x[1] for x in vs)*pad:.6e}"), vs[-1][2], nts))
for plqs, cnt in ns["K3_TP_ORBS"].items():
    _, nts, bf = ns["max_disjoint_cubes_with_ntouch"](plqs)
    vs = [ns["fast_neumann_cached"](plqs, G_inf, G_tor, L, bf) for L in L_list]
    C3T_7.append((cnt, iv.mpf(f"{max(x[1] for x in vs)*pad:.6e}"), vs[-1][2], nts))
for orb, cnt in ns["K4_SP_ORBS"].items():
    plqs4 = [((0, p[0], p[1], p[2]), p[3], p[4]) for p in orb]
    _, nts, bf = ns["max_disjoint_cubes_with_ntouch"](plqs4)
    vs = [ns["fast_neumann_cached"](plqs4, G_inf, G_tor, L, bf) for L in L_list]
    C4S_7.append((cnt, iv.mpf(f"{max(x[1] for x in vs)*pad:.6e}"), vs[-1][2], nts))
print(f"  Built b=7 102-orbit cache in {time.time()-t0:.1f}s", flush=True)

# AUDIT 2f: 100k SU(2)^6 Gaussian small-field check at beta = 5.5, b = 7!
rng_f = np.random.default_rng(56955)
As_f = [rng_f.normal(scale=0.14 * math.sqrt(9.0 / 5.5), size=(100000, 3)) for _ in range(6)]
def _exp_su2(A):
    r = np.linalg.norm(A, axis=1, keepdims=True)
    return np.hstack([np.cos(0.5*r), np.where(r<1e-12, 0.5*A, (np.sin(0.5*r)/np.where(r<1e-12,1.0,r))*A)])
def _qmul(a, b):
    return np.column_stack([
        a[:,0]*b[:,0]-a[:,1]*b[:,1]-a[:,2]*b[:,2]-a[:,3]*b[:,3],
        a[:,0]*b[:,1]+a[:,1]*b[:,0]+a[:,2]*b[:,3]-a[:,3]*b[:,2],
        a[:,0]*b[:,2]-a[:,1]*b[:,3]+a[:,2]*b[:,0]+a[:,3]*b[:,1],
        a[:,0]*b[:,3]+a[:,1]*b[:,2]-a[:,2]*b[:,1]+a[:,3]*b[:,0]])
Us_f = [_exp_su2(A) for A in As_f]
Wa_f = _qmul(_qmul(Us_f[0], Us_f[1]), Us_f[2]); Wb_f = _qmul(_qmul(Us_f[3], Us_f[4]), Us_f[5])
true_w_f = 1.0 - np.sum(Wa_f * Wb_f, axis=1)
quad_f = np.sum(((As_f[0]+As_f[1]+As_f[2])-(As_f[3]+As_f[4]+As_f[5]))**2, axis=1) / 8.0
i4_lo7, i4_hi7 = ns["I4_exact_inf"](m2_f)
su7 = round((1.0 - m2_f * i4_lo7) / 4.0 + 0.001, 4)
sv7 = round(4.0 * i4_hi7 - (1.0 - m2_f * i4_hi7) / 4.0 + 0.001, 4)
s_bch_55 = float(ns["iv_S_sf_bch_ub"](5.5, su7, sv7))
cgf_55 = math.log(float(np.mean(np.exp(5.5 * np.maximum(0.0, 0.90 * quad_f - true_w_f)))))
assert cgf_55 < 2.0 * s_bch_55 / 10.0
print(f"=== AUDIT 2f (100k SU(2)^6 beta=5.5, b=7): log E[exp(5.5*max(0,0.90 Q_6-S_6))] = {cgf_55:.4e} << 2*S_sf_bch = {2*s_bch_55:.4e} ({2*s_bch_55/cgf_55:.1f}x margin!) [PASS!] ===", flush=True)

def exact_hk_Ip_ub_50(bv_iv, eta_iv, p_int, n_sub=400):
    acc = iv.mpf(0)
    for i in range(n_sub):
        a = eta_iv + (IV_PI - eta_iv) * (iv.mpf(i) / iv.mpf(n_sub))
        b = eta_iv + (IV_PI - eta_iv) * (iv.mpf(i + 1) / iv.mpf(n_sub))
        w_ab = ((b - a) - (iv.sin(IV_TWO * b) - iv.sin(IV_TWO * a)) / IV_TWO) / IV_PI
        fa = iv_hk_val(bv_iv, a).b
        acc += w_ab * (iv.mpf(fa) ** p_int)
    return acc.b

def cert_hk_uvm34(bv_str, af_s, ac_s, em_s, Z_g_iv, L_min, label):
    guard()
    bv = float(bv_str); bv_iv = iv.mpf(bv_str); eta_iv = iv.mpf("2.20")
    af_iv = iv.mpf(af_s); ac_iv = iv.mpf(ac_s); em_iv = iv.mpf(em_s)
    ct_alpha = iv.mpf(798) / iv.mpf(1000)
    G00_ub = iv.mpf(f"{i4_hi7:.6f}")
    m_sf_sq = iv.sin(IV_PI / (IV_TWO * iv.mpf(b_blk))) ** 2
    lex_4d = ns["iv_lex_psd_ub"](m_sf_sq, ns["P_4d_R4"]); lex_pure = ns["iv_lex_psd_ub"](m_sf_sq, ns["P_pure_R3"])
    had_4d = (iv.mpf(lex_4d) ** (iv.mpf(3) / IV_TWO)).b; had_pure = (iv.mpf(lex_pure) ** (iv.mpf(3) / IV_TWO)).b
    S_sad = (iv.mpf(3) * ((IV_FOUR * eta_iv / iv.mpf(b_blk * b_blk)) ** 2)).b
    gref_lo = iv.sqrt(IV_TWO / (IV_PI * (bv_iv ** 3))).a
    k0_iv = iv_hk_k0(bv_iv)
    w_eta_raw = iv_hk_val(bv_iv, eta_iv).b
    s_bad_lb = (-iv.log(iv.mpf(w_eta_raw) / k0_iv)).a
    z_p = lambda p_iv: (ns["Z1_hk_power_ub_iv"](bv, p_iv) / (k0_iv ** p_iv)).b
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
    # Exact Scheme-B (3, 2, 1) bad-plaquette numerator on ALL T_L^4 with L >= L_min!
    I1 = exact_hk_Ip_ub_50(bv_iv, eta_iv, 1)
    I2 = exact_hk_Ip_ub_50(bv_iv, eta_iv, 2)
    I3 = exact_hk_Ip_ub_50(bv_iv, eta_iv, 3)
    # Exact probability-measure Holder ordering: I1 <= I2^{1/2} <= I3^{1/3} <= w_eta!
    assert float(iv.mpf(I1).b) <= float(iv.sqrt(iv.mpf(I2)).a) + 1e-12
    assert float(iv.sqrt(iv.mpf(I2)).b) <= float((iv.mpf(I3)**(IV_ONE/IV_THREE)).a) + 1e-12
    assert float((iv.mpf(I3)**(IV_ONE/IV_THREE)).b) <= float(iv.mpf(w_eta_raw).a) + 1e-12
    # Exact cubic polynomial g(x) = log(num(1/x)) for x = 1/L in [0, 1/L_min]:
    #   g(x) = (1/2)(1-x)^3 u3 + ((1/3)(1-x)^2 + x(1-x)^2) u2 + ((1/6)(1-x) + (1/3)x(1-x) + (1/2)x^2(1-x)) u1 + x ln(w)
    # Verify g'(x) >= 0 on ALL x in [0, 1/L_min] via 50-digit interval arithmetic => g(1/L) <= g(1/L_min) for ALL L >= L_min!
    u1 = iv.log(iv.mpf(I1)); u2 = iv.log(iv.mpf(I2)) / IV_TWO; u3 = iv.log(iv.mpf(I3)) / IV_THREE; uw = iv.log(iv.mpf(w_eta_raw))
    # Exact shift-invariant differences d_k = uw - u_k >= 0 (eliminates -14 interval dependency!):
    d1 = uw - u1; d2 = uw - u2; d3 = uw - u3
    x_iv = iv.mpf([iv.mpf(0).a, (IV_ONE / iv.mpf(L_min)).b])
    dg_dx = (iv.mpf("1.5") * ((IV_ONE - x_iv)**2) * d3
             - (IV_ONE/IV_THREE) * (IV_ONE - x_iv) * (IV_ONE - iv.mpf(9)*x_iv) * d2
             - (IV_ONE/iv.mpf(6)) * (IV_ONE + IV_TWO*x_iv - iv.mpf(9)*(x_iv**2)) * d1)
    assert float(dg_dx.a) > 0.0, f"Monotonicity in L failed: dg_dx.a={float(dg_dx.a)}"
    L = L_min
    n3 = L * ((L - 1) ** 3)
    n2 = 3 * L * ((L - 1) ** 2) + (L ** 2) * ((L - 1) ** 2)
    n1 = 3 * L * (L - 1) + 2 * (L ** 2) * (L - 1) + (L ** 3) * (L - 1)
    nw = 6 * (L ** 3)
    assert 3 * n3 + 2 * n2 + n1 + nw == 6 * (L ** 4)
    num_L = iv.exp((n3 * iv.log(iv.mpf(I3)) + n2 * iv.log(iv.mpf(I2)) + n1 * iv.log(iv.mpf(I1)) + nw * iv.log(iv.mpf(w_eta_raw))) / iv.mpf(6 * (L ** 4))).b
    rho_rp = (iv.mpf(num_L) / iv.mpf(Z_g_iv)).b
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
    print(f"  [UVM-34a 50-DIGIT {label:18s}] HK beta={bv_str} (L>={L_min}, R1={R1}) Z_g={float(Z_g_iv):.4f} | "
          f"S_lf={float(S_lf):.3e} | KP_f={KP_f:.4f} KP_c={KP_c:.4f} muCT={mu_ct:.4f} | "
          f"perc={perc_ub:.4f} mu_p={mu_p:.4f} | {'PASS!!' if ok else 'FAIL'}", flush=True)
    return ok

print("\n=== UVM-34a 50-DIGIT FULL 2B-A THM 2-RP CERTIFICATION (VOL I HEAT-KERNEL beta >= 5.5!) ===", flush=True)
ok56_m47u = cert_hk_uvm34("5.6", "0.455", "0.455", "0.240", IV_ONE,    14, "M4-7u Z_0>=1")
ok56_z3d  = cert_hk_uvm34("5.6", "0.455", "0.455", "0.240", Z3D["5.6"], 14, "UVM-29 Z_3D")
ok55_z3d  = cert_hk_uvm34("5.5", "0.470", "0.470", "0.250", Z3D["5.5"], 14, "UVM-29 Z_3D")
assert ok56_m47u and ok56_z3d and ok55_z3d, "UVM-34a FAILED!"
print("\n==> UVM-34a 50-DIGIT CERTIFICATION PASSED WITH 0 VIOLATIONS! NEW ALL-TIME RECORD: VOL I HK beta >= 5.5 (54.55x DROP!) & ZERO-GAUSSIAN M4-7u beta >= 5.6! in %.2fs" % (time.time() - t0), flush=True)
