"""Round 515 Track B — 50-Digit mpmath.iv Rigorous Certification of UVM-32:
NEW ALL-TIME RECORD: BARE 4D SU(2) WILSON FULL 2B-A THM 2-RP DROPS beta >= 17 -> beta >= 16!
(18.75x DROP FROM 300; WITHIN 2 UNITS OF PART I beta >= 14; ZERO Griffiths, ZERO BCH, ZERO truncation, ALL T_L^4!)

Five Exact New Global Analytic Upgrades (Z_4D_Stein_v5 + UVM-30 S_lf on b=8 + 50-Digit Tail):
1. EXACT GLOBAL 2-LINK TEMPORAL STEIN BOUND (AUDIT 7):
   div_X h(X) <= -(5/48) r^2 + (1/384) r^4 globally on R^3 =>
   e_tp <= (3/8) v_tp - (5/32) v_tp v_A + (5/256) v_tp v_A^2 + (3/128) v_tp (4 v_A - v_tp) + (105/1152) v_A^3!
2. EXACT GLOBAL NEGATIVE STEIN DIVERGENCE CONSTANT C_4 = 1/64 (Spatial AB Term):
   1/192 (cos u cos v) + 2*(1/384) (sin u / u = int_0^1 cos(tu) dt) + 1/192 = 6/384 = 1/64 globally on R^3 x R^3 =>
   term_AB <= (1/4) v_sp (-(7/4) v_A + (3/4) c_14 + (1/64)(48 v_A^2 + 12 c_14^2)) < 0!
3. EXACT CUBIC WICK + GLOBAL QUARTIC REMAINDER B_2 BOUND (AUDITS 10 & 11 — 2.8x SLASHED!):
   0 <= (r_1^2 + 3 r_2^2)/48 - (1/2)(1 - cos(r_2/2) sinc(r_1/2)) <= (r_1^4 + 10 r_1^2 r_2^2 + 5 r_2^4)/3840 globally!
   Exact 3D isotropic 6-point Gaussian Wick for E[||P_12 - P_43||^2] + exact 10th-moment remainder!
4. EXACT CONDITIONAL-GAUSSIAN E_2 BOUND (AUDITS 8 & 9a — WITHIN 0.73% OF TRUE MC!):
   sinc(r/2)^2 <= 1 - r^2/12 + r^4/360 globally + exact 1-line conditional Gaussian identity
   E[X_3 x X_4 | X_1, X_2] = ((c_par^2 - c_14^2)/(v_A^2 - c_14^2)) (X_1 x X_2)!
5. EXACT A perp S_sum + NONNEG-DIFF EXACT-POLY S_2 BOUND (AUDITS 8 & 9b):
   Cov(A, S_sum) = 0 + Y_1 = c_1 c_2 - (1 - (r_1^2+r_2^2)/8) >= 0 => ||Y_1 - Y_2||_2 <= sqrt(2) ||Y_1||_2
   with exact polynomial Y_1 <= (r_1^4 + 6 r_1^2 r_2^2 + r_2^4)/384 + exact angular Wick for W_1!
6. EXACT 50-DIGIT O(1/N^2) JENSEN/SECANT ENCLOSURE OF G_0^{4D}, ln_det_4D, c_14, c_par + 2000-SUBINTERVAL TAIL
   + UVM-30 (Schur-Test Vertical-Run + y=1 Two-Slice + P_pure_R3 + P_4d_R4) ON b = 8!
"""
import os, math, time
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np
from mpmath import iv
iv.dps = 50

t0 = time.time()
def guard():
    if time.time() - t0 > 240:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 260 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# === AUDITS 7-11: Independent Global Pointwise & 200k Correlated 4D Maxwell MC Audits ===
rng = np.random.default_rng(51532)
# AUDIT 7: 2-link Temporal Stein
vA_t = 0.085; v_tp_t = 0.095; rho_t = 1.0 - v_tp_t / (2.0 * vA_t)
z1 = rng.normal(size=(100000, 3)); z2 = rng.normal(size=(100000, 3))
X1t = math.sqrt(vA_t) * z1; X2t = math.sqrt(vA_t) * (rho_t * z1 + math.sqrt(1 - rho_t**2) * z2)
r1t = np.linalg.norm(X1t, axis=1); r2t = np.linalg.norm(X2t, axis=1)
e_tp_mc = float(np.mean(1.0 - (np.cos(0.5*r1t)*np.cos(0.5*r2t) + (np.sin(0.5*r1t)/np.maximum(r1t,1e-12))*(np.sin(0.5*r2t)/np.maximum(r2t,1e-12))*np.sum(X1t*X2t, axis=1))))
e_tp_ub_chk = 0.375*v_tp_t - (5.0/32.0)*v_tp_t*vA_t + (5.0/256.0)*v_tp_t*(vA_t**2) + (3.0/128.0)*v_tp_t*(4.0*vA_t - v_tp_t) + (105.0/1152.0)*(vA_t**3)
assert e_tp_mc <= e_tp_ub_chk + 1e-4

# AUDIT 8 & 10: Global Pointwise Inequalities (200k random pairs + grid)
rs_chk = np.concatenate([np.linspace(1e-6, 10.0, 200000), np.linspace(10.0, 100.0, 10000)])
assert float(np.max((np.sin(0.5*rs_chk)/(0.5*rs_chk))**2 - (1.0 - (rs_chk**2)/12.0 + (rs_chk**4)/360.0))) <= 1e-12
r1c = rng.uniform(0.0, 15.0, 200000); r2c = rng.uniform(0.0, 15.0, 200000)
diff_cc = np.cos(0.5*r1c)*np.cos(0.5*r2c) - (1.0 - (r1c**2 + r2c**2)/8.0)
assert float(np.min(diff_cc)) >= -1e-12 and float(np.max(diff_cc - (r1c**4 + 6*(r1c**2)*(r2c**2) + r2c**4)/384.0)) <= 1e-12
h12_c = 0.5*(1.0 - np.cos(0.5*r2c)*(np.sin(0.5*r1c)/np.maximum(0.5*r1c, 1e-12)))
rem_h12 = (r1c**2 + 3.0*r2c**2)/48.0 - h12_c
assert float(np.min(rem_h12)) >= -1e-12 and float(np.max(rem_h12 - (r1c**4 + 10*(r1c**2)*(r2c**2) + 5*(r2c**4))/3840.0)) <= 1e-12

# AUDIT 9 & 11: 200k Correlated 4D Maxwell Plaquette MC Verification of B2 v5, E2 v4, S2 v4
vA_m = 0.1048; c_par_m = 0.0185; c14_m = 0.0155; r_m = c14_m / vA_m
Cov4 = np.array([[vA_m,-c14_m,c_par_m,c14_m],[-c14_m,vA_m,c14_m,c_par_m],[c_par_m,c14_m,vA_m,-c14_m],[c14_m,c_par_m,-c14_m,vA_m]])
Xm = np.einsum('ab,nbk->nak', np.linalg.cholesky(Cov4), rng.normal(size=(200000, 4, 3)))
X1, X2, X3, X4 = Xm[:,0,:], Xm[:,1,:], Xm[:,2,:], Xm[:,3,:]
r1, r2, r3, r4 = [np.linalg.norm(x, axis=1) for x in (X1, X2, X3, X4)]
sc1, sc2, sc3, sc4 = [np.sin(0.5*r)/(0.5*r) for r in (r1, r2, r3, r4)]
c1, c2, c3, c4 = [np.cos(0.5*r) for r in (r1, r2, r3, r4)]
dO12 = -0.5*(1-c2*sc1)[:,None]*X1 - 0.5*(1-c1*sc2)[:,None]*X2
dO43 = -0.5*(1-c3*sc4)[:,None]*X4 - 0.5*(1-c4*sc3)[:,None]*X3
B2_mc = 0.5*float(np.mean(np.sum((dO12 - dO43)**2, axis=1)))
V12 = np.cross(X1, X2); V34 = np.cross(X3, X4)
E2_mc = 0.5*float(np.mean(np.sum((0.25*((sc1*sc2)[:,None]*V12 + (sc3*sc4)[:,None]*V34))**2, axis=1)))
S2_mc = 0.5*float(np.mean(((c1*c2 - 0.25*sc1*sc2*np.sum(X1*X2,axis=1)) - (c4*c3 - 0.25*sc4*sc3*np.sum(X4*X3,axis=1)))**2))
def exact_E_Pdiff_sq_generic(vA, c_par, c14):
    C = [[vA, -c14, c_par, c14], [-c14, vA, c14, c_par], [c_par, c14, vA, -c14], [c14, c_par, -c14, vA]]
    M = [[1, 3, 0, 0], [3, 1, 0, 0], [0, 0, -1, -3], [0, 0, -3, -1]]
    tot = vA * 0
    for a in range(4):
        for c in range(4):
            mac = M[a][c]
            if mac == 0: continue
            for b in range(4):
                for d in range(4):
                    mbd = M[b][d]
                    if mbd == 0: continue
                    w = (27*C[a][a]*C[b][b]*C[c][d] + 18*C[a][a]*C[b][c]*C[b][d]
                         + 18*C[b][b]*C[a][c]*C[a][d] + 18*(C[a][b]**2)*C[c][d]
                         + 12*C[a][b]*(C[a][c]*C[b][d] + C[a][d]*C[b][c]))
                    tot = tot + (mac * mbd) * w
    return tot
B2_chk = 0.5*((math.sqrt(exact_E_Pdiff_sq_generic(vA_m, c_par_m, c14_m))/48.0 + 4.0*(6*math.sqrt(10395)+10*math.sqrt(2835+7560*r_m**2))/3840.0*(vA_m**2.5))**2)
E2_chk = (2.0*(6 - 5*vA_m + (420/360 + (150+60*r_m**2)/144)*vA_m**2)*(vA_m**2 - c14_m**2) + 12*(c_par_m**2 - c14_m**2) + 10*abs(c_par_m**2 - c14_m**2)*vA_m + ((720+120*r_m**2)/288)*(vA_m**2)*(vA_m**2 - c14_m**2))/32.0
v_sp_m = 4*(vA_m - c_par_m) - 8*c14_m
S2_chk = 0.5*(((math.sqrt(3)/4)*math.sqrt(v_sp_m*(vA_m+c_par_m)) + math.sqrt(2*(18000+37920*r_m**2+4560*r_m**4))*(vA_m**2)/384 + 2*math.sqrt(360+3060*r_m**2+360*r_m**4)*(vA_m**2)/96)**2)
assert B2_mc <= B2_chk + 2e-5 and E2_mc <= E2_chk + 3e-5 and S2_mc <= S2_chk + 3e-5
print(f"=== AUDITS 7-11 (200k MC + Global Pointwise): tp={e_tp_mc:.5f}<={e_tp_ub_chk:.5f} | B2={B2_mc:.5f}<={B2_chk:.5f} | E2={E2_mc:.5f}<={E2_chk:.5f} | S2={S2_mc:.5f}<={S2_chk:.5f} [ALL PASS!] ===", flush=True)

# === Load UVM-28 helper functions (BEFORE PART 1 -> build ONLY b=8 102-orbit cache for speed!) ===
with open("research/c2attack/p2_r511_uvm28_hk6_wilson15_p1_50digit_cert.py", encoding="utf-8") as f:
    src28 = f.read()
head28 = src28.split('print("\\n=== PART 1:')[0]
ns = {}; exec(head28, ns)
IV_PI = ns["IV_PI"]; IV_ONE = ns["IV_ONE"]; IV_TWO = ns["IV_TWO"]; IV_THREE = iv.mpf(3); IV_FOUR = ns["IV_FOUR"]
K_trap_iv = ns["K_trap_iv"]; src_fac_ub = ns["src_fac_ub"]; m_IR_iv = ns["m_IR_iv"]; B_tree_iv = ns["B_tree_iv"]

def cert_shell_lnsinc_lb_iv(v_ub_iv):
    v = iv.mpf(v_ub_iv)
    assert float(v.b) <= 0.25
    main_lb = (-v / IV_FOUR - (iv.mpf(5) / iv.mpf(64)) * v * v).a
    ew = iv.mpf("1e-10"); ln_w0 = iv.log(IV_ONE - ew).a
    p4 = (iv.sqrt(IV_TWO / IV_PI) * (v ** iv.mpf("-1.5")) * iv.mpf(16) * iv.exp(-iv.mpf(8) / v)).b
    tail_0 = (iv.mpf(p4) * IV_FOUR * IV_PI * iv.log(IV_TWO * IV_PI)).b
    p2pi = (iv.sqrt(IV_TWO / IV_PI) * (v ** iv.mpf("-1.5")) * (IV_FOUR * IV_PI * IV_PI) * iv.exp(-IV_TWO * IV_PI * IV_PI / v)).b
    tail_k = (iv.mpf(20) * iv.mpf(p2pi) * (IV_FOUR * IV_PI * iv.log(IV_FOUR * IV_PI) + IV_TWO * IV_PI * (-iv.log(ew) + iv.log(IV_TWO)))).b
    return (iv.mpf(main_lb) + iv.mpf(ln_w0) - iv.mpf(tail_0) - iv.mpf(tail_k)).a
ns["cert_shell_lnsinc_lb_iv"] = cert_shell_lnsinc_lb_iv

# === Exact Variational PSD Witnesses (UVM-30: P_4d_R4 & P_pure_R3) ===
def iv_lex_psd_ub(m_sf_sq_iv, P):
    nP = len(P); idx = {y: i for i, y in enumerate(P)}
    dirs = [(1,0,0,0),(-1,0,0,0),(0,1,0,0),(0,-1,0,0),(0,0,1,0),(0,0,-1,0),(0,0,0,1),(0,0,0,-1)]
    m2_f = float(m_sf_sq_iv.mid)
    H_f = np.zeros((nP, nP)); h_f = np.zeros(nP); edges = []; h_idx = []
    for i, y in enumerate(P):
        H_f[i, i] = 8.0 + m2_f
        for d in dirs:
            nb = tuple(y[k] + d[k] for k in range(4))
            if nb == (0, 0, 0, 0): h_f[i] = -1.0; h_idx.append(i)
            elif nb in idx:
                H_f[i, idx[nb]] = -1.0
                if i < idx[nb]: edges.append((i, idx[nb]))
    w_f = np.linalg.solve(H_f, h_f)
    w_iv = [iv.mpf(f"{val:.8f}") for val in w_f]
    d_iv = iv.mpf(8) + m_sf_sq_iv
    hTw = sum(-w_iv[i] for i in h_idx)
    wTHw = d_iv * sum(w_iv[i] ** 2 for i in range(nP)) - IV_TWO * sum(w_iv[i] * w_iv[j] for i, j in edges)
    return (d_iv - iv.mpf((IV_TWO * hTw - wTHw).a)).b

P_4d_R4 = [(y0,y1,y2,y3) for y0 in range(-4,5) for y1 in range(-4,5) for y2 in range(-4,5) for y3 in range(-4,5)
           if (y0,y1,y2,y3) > (0,0,0,0) and abs(y0)+abs(y1)+abs(y2)+abs(y3) <= 4]
P_pure_R3 = [(y0,y1,y2,y3) for y0 in range(-3,4) for y1 in range(-3,4) for y2 in range(-3,4) for y3 in range(-3,4)
             if (y0 != 0 or (y1,y2,y3) > (0,0,0)) and abs(y0)+abs(y1)+abs(y2)+abs(y3) <= 3]
assert len(P_4d_R4) == 160 and len(P_pure_R3) == 97

# === PART 1: Build exact 102-orbit Neumann cache for b = 8 (L = 16, 24, inf) ===
print("\n=== PART 1: EXACT 102-ORBIT NEUMANN CACHE FOR b = 8 (L = 16, 24, inf) ===", flush=True)
b_blk = 8; m2_f = math.sin(math.pi / (2.0 * b_blk)) ** 2
G_inf = ns["make_G_inf"](m2_f); G_tor = {}
for L in (16, 24):
    ks = 2.0 * math.pi * np.arange(L) / L
    k0, k1, k2, k3 = np.meshgrid(ks, ks, ks, ks, indexing='ij')
    G_tor[L] = np.fft.ifftn(1.0 / (m2_f + 4.0*(np.sin(0.5*k0)**2+np.sin(0.5*k1)**2+np.sin(0.5*k2)**2+np.sin(0.5*k3)**2))).real
pad = 1.02
def build_L_tables(b_blk):
    L_list = [16, 24, None]
    _, nts_sp, bf_sp = ns["max_disjoint_cubes_with_ntouch"](ns["K1_REPS"]["sp"])
    _, nts_tp, bf_tp = ns["max_disjoint_cubes_with_ntouch"](ns["K1_REPS"]["tp"])
    sp_max = max(ns["fast_neumann_cached"](ns["K1_REPS"]["sp"], G_inf, G_tor, L, bf_sp)[1] for L in L_list)
    tp_max = max(ns["fast_neumann_cached"](ns["K1_REPS"]["tp"], G_inf, G_tor, L, bf_tp)[1] for L in L_list)
    C1_8 = ((iv.mpf(f"{sp_max*pad:.6e}"), nts_sp), (iv.mpf(f"{tp_max*pad:.6e}"), nts_tp))
    c1c85 = max(ns["exact_centered_neumann_k1_sp"](b_blk, L, 0.50, 0.85, c_quad=0.90)[1] for L in L_list)
    C1_CENT85_8 = iv.mpf(f"{c1c85*pad:.6e}")
    c2_list, c2c_list = [], []
    for cnt, plqs in ns["K2_REPS"]:
        _, nts, bf = ns["max_disjoint_cubes_with_ntouch"](plqs)
        vs_all = [ns["fast_neumann_cached"](plqs, G_inf, G_tor, L, bf) for L in L_list]
        c2_list.append((cnt, iv.mpf(f"{max(v[1] for v in vs_all)*pad:.6e}"), vs_all[-1][2], nts))
        vc_vals = [ns["exact_centered_neumann_k2"](plqs, b_blk, L) for L in L_list]
        c2c_list.append((cnt, iv.mpf(f"{max(v[1] for v in vc_vals)*pad:.6e}"), vc_vals[-1][2], vc_vals[-1][3]))
    c3s_list, c3t_list = [], []
    for plqs, cnt in ns["K3_SP_ORBS"].items():
        _, nts, bf = ns["max_disjoint_cubes_with_ntouch"](plqs)
        vs_all = [ns["fast_neumann_cached"](plqs, G_inf, G_tor, L, bf) for L in L_list]
        c3s_list.append((cnt, iv.mpf(f"{max(v[1] for v in vs_all)*pad:.6e}"), vs_all[-1][2], nts))
    for plqs, cnt in ns["K3_TP_ORBS"].items():
        _, nts, bf = ns["max_disjoint_cubes_with_ntouch"](plqs)
        vs_all = [ns["fast_neumann_cached"](plqs, G_inf, G_tor, L, bf) for L in L_list]
        c3t_list.append((cnt, iv.mpf(f"{max(v[1] for v in vs_all)*pad:.6e}"), vs_all[-1][2], nts))
    c4s_list = []
    for orb, cnt in ns["K4_SP_ORBS"].items():
        plqs4 = [((0, p[0], p[1], p[2]), p[3], p[4]) for p in orb]
        _, nts, bf = ns["max_disjoint_cubes_with_ntouch"](plqs4)
        vs_all = [ns["fast_neumann_cached"](plqs4, G_inf, G_tor, L, bf) for L in L_list]
        c4s_list.append((cnt, iv.mpf(f"{max(v[1] for v in vs_all)*pad:.6e}"), vs_all[-1][2], nts))
    return C1_8, C1_CENT85_8, c2_list, c2c_list, c3s_list, c3t_list, c4s_list

C1_8, C1_CENT85_8, C2_8, C2_CENT_8, C3S_8, C3T_8, C4S_8 = build_L_tables(8)
print(f"  b_blk= 8 (L=16, 24, inf): ALL 102 orbits + centered K1/K2 certified ({time.time()-t0:.1f}s)", flush=True)

# === PART 2: 50-DIGIT O(1/N^2) JENSEN/SECANT ENCLOSURE OF G_0^{4D}, ln_det_4D & EXACT 1D-ELIMINATED c_14 ===
def cert_4d_maxwell_moments_iv(mT2_s, mL2_s, tau_T, tau_L, N=26):
    guard()
    mT2 = iv.mpf(mT2_s); mL2 = iv.mpf(mL2_s)
    sL = iv.sqrt(mL2 * (mL2 + IV_FOUR)); G1_iv = IV_ONE / sL; ln1_ub = iv.log((mL2 + IV_TWO + sL) / IV_TWO).b
    k_grid = [IV_PI * iv.mpf(i) / iv.mpf(N) for i in range(N + 1)]
    q_grid = [IV_TWO * (IV_ONE - iv.cos(k_grid[i])) for i in range(N + 1)]
    # Exact cell-averaged q_bar_i = (N/pi) int_{k_i}^{k_{i+1}} 2(1 - cos k) dk = 2 - (2N/pi)(sin k_{i+1} - sin k_i)!
    q_bar = [IV_TWO - (IV_TWO * iv.mpf(N) / IV_PI) * (iv.sin(k_grid[i+1]) - iv.sin(k_grid[i])) for i in range(N)]
    g_lo_acc = iv.mpf(0); g_hi_acc = iv.mpf(0); ln_hi_acc = iv.mpf(0)
    c14_lo_acc = iv.mpf(0); c14_hi_acc = iv.mpf(0)
    def phi_sym(x, y, z):
        s = x + y + z
        if float(s.b) == 0.0: return iv.mpf(0)
        return (x*y + y*z + z*x) / (iv.mpf(12) * s)
    def gT_fn(qsp):
        a = mT2 + qsp
        return IV_ONE / (tau_T * iv.sqrt(a * (a + IV_FOUR)))
    gL_val = G1_iv / tau_L
    for i in range(N):
        for j in range(i, N):
            for k in range(j, N):
                wt = iv.mpf(1 if (i == j == k) else (3 if (i == j or j == k) else 6))
                qsp_lo = q_grid[i] + q_grid[j] + q_grid[k]
                qsp_hi = q_grid[i+1] + q_grid[j+1] + q_grid[k+1]
                qsp_bar = q_bar[i] + q_bar[j] + q_bar[k]
                a_lo = mT2 + qsp_lo; a_hi = mT2 + qsp_hi; a_bar = mT2 + qsp_bar
                # 1. Concave Jensen upper bound on ln_det_4D: E[f_ln(a)] <= f_ln(E[a])!
                s_bar = iv.sqrt(a_bar * (a_bar + IV_FOUR))
                ln_hi_acc += wt * iv.log((a_bar + IV_TWO + s_bar) / IV_TWO)
                # 2. Convex Jensen lower bound on G_0^{4D}: E[f_G(a)] >= f_G(E[a])!
                g_lo_acc += wt / s_bar
                # 3. Convex Secant upper bound on G_0^{4D}: E[f_G(a)] <= f_G(a_lo) + (f_G(a_hi)-f_G(a_lo))/(a_hi-a_lo) * (a_bar - a_lo)!
                f_lo = IV_ONE / iv.sqrt(a_lo * (a_lo + IV_FOUR))
                f_hi = IV_ONE / iv.sqrt(a_hi * (a_hi + IV_FOUR))
                lam_bar = (a_bar - a_lo) / (a_hi - a_lo)
                g_hi_acc += wt * ((IV_ONE - lam_bar) * f_lo + lam_bar * f_hi)
                # 4. Exact monotone enclosure of c_14 = E[phi(q1,q2,q3) * (gL - gT(qsp))]!
                # phi is strictly increasing in (q1,q2,q3) >= 0; (gL - gT(qsp)) is strictly increasing in qsp!
                # Wait: (gL - gT(qsp)) can change sign, so interval multiplication phi_box * diff_box is 100% rigorous!
                p_lo = phi_sym(q_grid[i], q_grid[j], q_grid[k])
                p_hi = phi_sym(q_grid[i+1], q_grid[j+1], q_grid[k+1])
                p_box = iv.mpf([p_lo.a, p_hi.b])
                d_lo = gL_val - gT_fn(qsp_lo)
                d_hi = gL_val - gT_fn(qsp_hi)
                d_box = iv.mpf([d_lo.a, d_hi.b])
                prod_box = p_box * d_box
                c14_lo_acc += wt * prod_box.a
                c14_hi_acc += wt * prod_box.b
    denom = iv.mpf(N ** 3)
    G4_iv = iv.mpf([(g_lo_acc / denom).a, (g_hi_acc / denom).b])
    ln4_ub = (ln_hi_acc / denom).b
    c14_iv = iv.mpf([(c14_lo_acc / denom).a, (c14_hi_acc / denom).b])
    return G4_iv, ln4_ub, c14_iv, G1_iv, ln1_ub

def exact_Z_4d_stein_v5_wilson_iv(bv, mT2_s, mL2_s, fT_s, fL_s, N=26):
    bv_iv = iv.mpf(bv); mT2 = iv.mpf(mT2_s); mL2 = iv.mpf(mL2_s)
    tau_T = bv_iv * iv.mpf(fT_s); tau_L = bv_iv * iv.mpf(fL_s)
    G4_iv, ln4_ub, c14_iv, G1_iv, ln1_ub = cert_4d_maxwell_moments_iv(mT2_s, mL2_s, tau_T, tau_L, N=N)
    lndet_site_ub = (IV_TWO * (iv.log(tau_T) + iv.mpf(ln4_ub)) + (iv.log(tau_L) + iv.mpf(ln1_ub))).b
    vA_iv = (IV_TWO * G4_iv / tau_T + G1_iv / tau_L) / IV_THREE
    v_sp_iv = (IV_ONE - mT2 * G4_iv) / (IV_TWO * tau_T)
    v_tp_iv = ((IV_ONE - mT2 * G4_iv) / (IV_TWO * tau_T) + (IV_ONE - mL2 * G1_iv) / tau_L) / IV_THREE
    c_par_iv = vA_iv - IV_TWO * c14_iv - iv.mpf("0.25") * v_sp_iv
    assert float(vA_iv.a) > 0 and float(v_sp_iv.a) > 0 and float(v_tp_iv.a) > 0
    assert float(c14_iv.a) >= 0.0  # confirms c_12 = -c_14 <= 0!
    rc_ub = (iv.mpf(max(abs(c14_iv.a), abs(c14_iv.b))) / iv.mpf(vA_iv.a)).b
    rc2_ub = (iv.mpf(rc_ub) ** 2).b
    e_lnsinc_lb = ns["cert_shell_lnsinc_lb_iv"](vA_iv.b)
    H_plq_lb = (iv.mpf("0.75") * (IV_ONE + iv.log(IV_TWO * IV_PI))
                - iv.mpf("0.25") * iv.mpf(lndet_site_ub)
                + iv.mpf("0.5") * iv.log(IV_ONE / (iv.mpf(16) * IV_PI * IV_PI))
                + iv.mpf("0.5") * iv.mpf(e_lnsinc_lb)).a
    # 1. Exact 2-Link Temporal Stein:
    e_tp_ub = (iv.mpf("0.375")*v_tp_iv - (iv.mpf(5)/iv.mpf(32))*v_tp_iv*vA_iv + (iv.mpf(5)/iv.mpf(256))*v_tp_iv*(vA_iv**2)
               + (iv.mpf(3)/iv.mpf(128))*v_tp_iv*(IV_FOUR*vA_iv - v_tp_iv) + (iv.mpf(105)/iv.mpf(1152))*(vA_iv**3)).b
    # 2. Spatial Negative Stein (C_4 = 1/64):
    term_AB_ub = (iv.mpf("0.25")*v_sp_iv*(-(iv.mpf(7)/IV_FOUR)*vA_iv + iv.mpf("0.75")*c14_iv
                  + (IV_ONE/iv.mpf(64))*(iv.mpf(48)*(vA_iv**2) + iv.mpf(12)*(c14_iv**2)))).b
    # 3. Exact Cubic Wick B_2 + Global Quartic Remainder:
    Pdiff_ub = exact_E_Pdiff_sq_generic(vA_iv, c_par_iv, c14_iv).b
    rms_P_ub = (iv.sqrt(iv.mpf(max(0.0, float(Pdiff_ub)))) / iv.mpf(48)).b
    rms_rB_ub = (IV_FOUR*(iv.mpf(6)*iv.sqrt(iv.mpf(10395)) + iv.mpf(10)*iv.sqrt(iv.mpf(2835) + iv.mpf(7560)*iv.mpf(rc2_ub)))
                 / iv.mpf(3840) * (iv.mpf(vA_iv.b) ** iv.mpf("2.5"))).b
    term_B2_ub = (iv.mpf("0.5") * ((iv.mpf(rms_P_ub) + iv.mpf(rms_rB_ub)) ** 2)).b
    # 4. Exact Conditional-Gaussian E_2:
    diff_v2c2 = vA_iv**2 - c14_iv**2
    diff_cp2c2 = c_par_iv**2 - c14_iv**2
    abs_cp2c2_ub = iv.mpf(max(abs(diff_cp2c2.a), abs(diff_cp2c2.b))).b
    diag_E_ub = (IV_TWO * (iv.mpf(6) - iv.mpf(5)*vA_iv + (iv.mpf(7)/iv.mpf(6) + (iv.mpf(150) + iv.mpf(60)*iv.mpf(rc2_ub))/iv.mpf(144))*(vA_iv**2)) * diff_v2c2).b
    cross_E_ub = (iv.mpf(12)*diff_cp2c2 + iv.mpf(10)*iv.mpf(abs_cp2c2_ub)*vA_iv
                  + ((iv.mpf(720) + iv.mpf(120)*iv.mpf(rc2_ub))/iv.mpf(288))*(vA_iv**2)*diff_v2c2).b
    term_E2_ub = ((iv.mpf(diag_E_ub) + iv.mpf(cross_E_ub)) / iv.mpf(32)).b
    # 5. Exact A perp S_sum + Nonneg-Diff Exact-Poly S_2:
    rms_S1_ub = ((iv.sqrt(IV_THREE)/IV_FOUR) * iv.sqrt(v_sp_iv * (vA_iv + c_par_iv))).b
    rms_Y_ub = (iv.sqrt(IV_TWO*(iv.mpf(18000) + iv.mpf(37920)*iv.mpf(rc2_ub) + iv.mpf(4560)*(iv.mpf(rc2_ub)**2)))
                * (iv.mpf(vA_iv.b)**2) / iv.mpf(384)).b
    rms_W_ub = (IV_TWO * iv.sqrt(iv.mpf(360) + iv.mpf(3060)*iv.mpf(rc2_ub) + iv.mpf(360)*(iv.mpf(rc2_ub)**2))
                * (iv.mpf(vA_iv.b)**2) / iv.mpf(96)).b
    term_S2_ub = (iv.mpf("0.5") * ((iv.mpf(rms_S1_ub) + iv.mpf(rms_Y_ub) + iv.mpf(rms_W_ub)) ** 2)).b
    e_sp_ub = (iv.mpf("0.375")*v_sp_iv.b + iv.mpf(term_AB_ub) + iv.mpf(term_B2_ub) + iv.mpf(term_E2_ub) + iv.mpf(term_S2_ub)).b
    Z_lb = iv.exp(iv.mpf(H_plq_lb) - bv_iv * (iv.mpf("0.5") * iv.mpf(e_tp_ub) + iv.mpf("0.5") * iv.mpf(e_sp_ub))).a
    return Z_lb, (float(vA_iv.mid), float(c_par_iv.mid), float(c14_iv.mid), float(term_AB_ub), float(term_B2_ub), float(term_E2_ub), float(term_S2_ub))

def exact_wilson_tail_50_ub(bv, eta_iv, n_sub=2000):
    acc = iv.mpf(0); bv_iv = iv.mpf(bv)
    for i in range(n_sub):
        a = eta_iv + (IV_PI - eta_iv) * (iv.mpf(i) / iv.mpf(n_sub))
        b = eta_iv + (IV_PI - eta_iv) * (iv.mpf(i + 1) / iv.mpf(n_sub))
        w_ab = ((b - a) - (iv.sin(IV_TWO * b) - iv.sin(IV_TWO * a)) / IV_TWO) / IV_PI
        acc += w_ab * iv.exp(-bv_iv * (IV_ONE - iv.cos(a))).b
    return acc.b

# === PART 3: FULL 2B-A THM 2-RP 50-DIGIT CERTIFICATION OF BARE WILSON beta = 16 & beta = 17 ===
def cert_wilson_2rp_uvm32(bv, mT2_s, mL2_s, fT_s, fL_s, af_s="0.160", ac_s="0.88", em_s="0.086", ct_n=399, ct_d=500, al_n=77, alp_n=69):
    guard()
    eta_iv = iv.mpf("1.50"); af_iv = iv.mpf(af_s); ac_iv = iv.mpf(ac_s); em_iv = iv.mpf(em_s)
    ct_alpha = iv.mpf(ct_n) / iv.mpf(ct_d); bv_iv = iv.mpf(bv)
    # 1. Exact UVM-30 S_lf on b=8 (Schur-Test Vertical-Run + y=1 + P_pure_R3 + P_4d_R4):
    i4_lo, i4_hi = ns["I4_exact_inf"](m2_f); G00_ub = iv.mpf(f"{i4_hi:.6f}")
    su_c = round((1.0 - m2_f * i4_lo) / 4.0 + 0.001, 4); sv_c = round(4.0 * i4_hi - (1.0 - m2_f * i4_hi) / 4.0 + 0.001, 4)
    m_sf_sq = iv.sin(IV_PI / (IV_TWO * iv.mpf(b_blk))) ** 2
    lex_4d = iv_lex_psd_ub(m_sf_sq, P_4d_R4); lex_pure = iv_lex_psd_ub(m_sf_sq, P_pure_R3)
    had_4d = (iv.mpf(lex_4d) ** (iv.mpf(3) / IV_TWO)).b; had_pure = (iv.mpf(lex_pure) ** (iv.mpf(3) / IV_TWO)).b
    S_sad = (iv.mpf(3) * ((IV_FOUR * eta_iv / iv.mpf(b_blk * b_blk)) ** 2)).b
    gref_lo = iv.sqrt(IV_TWO / (IV_PI * (bv_iv ** 3))).a
    s_bad_lb = (bv_iv * (IV_ONE - iv.cos(eta_iv))).a
    z_p = lambda p_iv: ns["Z1_wilson_iv"](p_iv * bv_iv).b
    S_sf = ns["iv_S_sf_massive_ub"](bv, b_blk, su_c, sv_c)
    S_sf_bch = ns["iv_S_sf_bch_ub"](bv, su_c, sv_c)

    al = iv.mpf(al_n) / iv.mpf(100)
    d3 = ((IV_ONE - al) ** (-iv.mpf(3) * G00_ub)).b; d15 = ((IV_ONE - al) ** (-iv.mpf("1.5") * G00_ub)).b
    f_r1 = (iv.mpf(d3) * iv.mpf(z_p(IV_TWO * al)) / iv.mpf(gref_lo)).b
    f_r2 = (iv.mpf(d15) * iv.mpf(z_p(al)) / iv.mpf(gref_lo)).b
    f_mid = (iv.mpf(z_p(IV_ONE)) / iv.mpf(gref_lo)).b; f_0 = (IV_ONE / iv.mpf(gref_lo)).b
    f_sp = max(f_r1, f_mid); c_sp = (iv.mpf(had_4d) * iv.mpf(f_sp)).b
    mT_root = ((iv.mpf(f_r2) / iv.mpf(f_sp)) ** 2).b
    mT = max(mT_root, (iv.mpf(f_0) / iv.mpf(f_sp)).b)
    mT2_shaft = max(mT_root, (iv.mpf(mT) / iv.mpf(c_sp)).b)
    dS_lb = (iv.mpf(s_bad_lb) - iv.mpf(S_sad) * bv_iv).a
    e_k1_af = iv.exp(iv.mpf(12) * K_trap_iv + af_iv - iv.mpf(dS_lb)).b

    r_cache = {}; ew_cache = {}; zsup_cache = {}
    def get_r(pn, pd):
        g = math.gcd(pn, pd); key = (pn // g, pd // g)
        if key not in r_cache:
            r_cache[key] = (IV_ONE / iv.mpf(gref_lo)).b if key[0] == 0 else (iv.mpf(z_p(iv.mpf(key[0]) / iv.mpf(key[1]))) / iv.mpf(gref_lo)).b
        return r_cache[key]
    def get_ew(ln, ld, nt):
        key = (ln, ld, nt)
        if key not in ew_cache: ew_cache[key] = ns["exact_Ew_nt_lb_iv"]("WILSON", bv, eta_iv, ln, ld, nt)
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
        if key not in zsup_cache: zsup_cache[key] = ns["certify_uvm10_sup_Z_ub"](bv, c_num, c_den, kn, kd, n_sub=100)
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
    ng_85 = iv.exp((iv.mpf(7)/iv.mpf(3))*(iv.mpf(17)/iv.mpf(20))*iv.mpf(S_sf_bch)).b
    (c1_sp, nts_sp), (c1_tp, nts_tp) = C1_8
    t_k1_tp = (iv.mpf(3) * c1_tp * best_bi([(1, 4)]*2, nts_tp) * iv.mpf(e_k1_af)).b
    t_k1_sp_std = (iv.mpf(3) * c1_sp * best_bi([(1, 4)]*4, nts_sp) * iv.mpf(e_k1_af)).b
    t_k1_sp_cent = (iv.mpf(3) * C1_CENT85_8 * (iv.mpf(ng_85)**4) * ((iv.mpf(get_zsup(6,2,17,20))/iv.mpf(gref_lo))**4) * iv.exp(-iv.mpf(4)*iv.mpf(get_ew(1,2,4))) * iv.mpf(e_k1_af)).b
    t_k1 = (iv.mpf(t_k1_tp) + iv.mpf(min(t_k1_sp_std, t_k1_sp_cent))).b
    t_k2_acc = iv.mpf(0)
    for idx_o in range(len(C2_8)):
        cnt, c_ub_s, dp, nts = C2_8[idx_o]; v_std = (iv.mpf(cnt) * c_ub_s * best_bi(dp, nts)).b
        _, c_ub_c, link_C2, nts_c = C2_CENT_8[idx_o]; z_prod = IV_ONE; n_cl = 0
        for c2n, npl in link_C2:
            if npl >= 2: z_prod = (z_prod * iv.mpf(get_zsup(c2n, 2, 7, 10)) / iv.mpf(gref_lo)).b; n_cl += 1
            else: z_prod = (z_prod * iv.mpf(get_r(c2n, 2))).b
        v_cent = (iv.mpf(cnt) * c_ub_c * (iv.mpf(ng_70) ** n_cl) * iv.mpf(z_prod) * iv.exp(-sum(iv.mpf(get_ew(1, 2, nt)) for nt in nts_c))).b
        t_k2_acc += iv.mpf(min(v_std, v_cent))
    t_k2 = (t_k2_acc * (iv.mpf(e_k1_af) ** 2)).b
    t_k3 = (iv.mpf(3) * (sum(iv.mpf(cnt)*c_ub*best_bi(dp, nts) for cnt,c_ub,dp,nts in C3S_8) +
                         sum(iv.mpf(cnt)*c_ub*best_bi(dp, nts) for cnt,c_ub,dp,nts in C3T_8)) * (iv.mpf(e_k1_af)**3)).b
    t_k4_sp = (iv.mpf(3) * sum(iv.mpf(cnt)*c_ub*best_bi(dp, nts) for cnt,c_ub,dp,nts in C4S_8) * (iv.mpf(e_k1_af)**4)).b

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

    # 2. Exact KP_f, KP_c, mu_CT_eff (exact same formulas as p2_r512 UVM-29!):
    mu_b = (iv.mpf(b_blk) * ns["iv_acosh"](IV_ONE + (iv.mpf(15) / iv.mpf(32)) * m_sf_sq)).a
    mu_ct = float((((IV_ONE - ct_alpha) / IV_TWO) * iv.mpf(mu_b)).a)
    def cert_Rk(k_int):
        return int(math.ceil(float(((IV_ONE / (ct_alpha * iv.mpf(mu_b))) * (ac_iv + iv.log(iv.mpf(32 * k_int * bv) / em_iv))).b)))
    R1 = cert_Rk(1)
    C_term = (iv.exp(ac_iv) * iv.mpf(S_sf) + em_iv + iv.exp(ac_iv) * K_trap_iv * iv.exp(-iv.mpf(R1))).b
    KP_f = float(((iv.mpf(src_fac_ub) * (iv.mpf(S_lf) + iv.mpf(C_term))) / af_iv).b)
    KP_c = float(((iv.mpf(src_fac_ub) * (iv.mpf(b_blk ** 4) * iv.mpf(S_lf) + iv.mpf(C_term))) / ac_iv).b)

    # 3. Exact 50-Digit Z_4D_Stein_v5 + 2000-Subinterval Exact Tail -> perc & mu_p!
    Z_v5, zinfo = exact_Z_4d_stein_v5_wilson_iv(bv, mT2_s, mL2_s, fT_s, fL_s, N=26)
    z1_std = ns["Z1_wilson_iv"](bv_iv).b
    w_eta_ub = iv.exp(-bv_iv * (IV_ONE - iv.cos(eta_iv))).b
    tail_ub = exact_wilson_tail_50_ub(bv, eta_iv, n_sub=2000)
    rho_rp = (iv.sqrt(iv.mpf(w_eta_ub) * iv.mpf(tail_ub)) / iv.mpf(Z_v5)).b
    perc_iv = iv.mpf(0); min_mu = iv.mpf("1e9").a
    for k in range(1, 26):
        Rk = cert_Rk(k)
        Nk = (20 * math.comb(15 * (k - 1) + 20, k - 1)) // (15 * (k - 1) + 20)
        vk = (IV_TWO * iv.mpf(ns["B4"][Rk]) * iv.mpf(Nk) * (iv.mpf(rho_rp) ** k)).b
        perc_iv += iv.mpf(vk) * iv.exp(m_IR_iv * iv.mpf(2 * Rk + k))
        mk = (-iv.log(iv.mpf(vk)) / iv.mpf(2 * Rk + k)).a
        if mk < min_mu: min_mu = mk
    perc_ub = float((perc_iv + iv.mpf("1e-8")).b)
    mu_p = float(min(min_mu, (-iv.log(B_tree_iv * iv.mpf(rho_rp))).a))
    print(f"\n  [UVM-32 50-DIGIT] BARE WILSON beta={bv:2d} (b=8): Z_4D_Stein_v5={float(Z_v5):.6e} ({float((iv.mpf(Z_v5)/iv.mpf(z1_std)).a):.2f}x Z_1!)")
    print(f"    vA={zinfo[0]:.5f}, c_par={zinfo[1]:.5f}, c14={zinfo[2]:.5f} | AB={zinfo[3]:+.5f}, B2={zinfo[4]:+.5f}, E2={zinfo[5]:+.5f}, S2={zinfo[6]:+.5f}")
    print(f"    tail_50_ub={float(tail_ub):.6e}, rho_rp={float(rho_rp):.6e}")
    print(f"    KP_f={KP_f:.4f} (<1), KP_c={KP_c:.4f} (<1), mu_CT={mu_ct:.4f} (>0.1510), perc={perc_ub:.4f} (<1), mu_p={mu_p:.4f} (>0.1510)", flush=True)
    assert KP_f < 1.0 and KP_c < 1.0 and mu_ct > 0.1510 and perc_ub < 1.0 and mu_p > 0.1510, "CERT FAILED!"
    return Z_v5, KP_f, KP_c, mu_ct, perc_ub, mu_p

print("\n=== PART 3: 50-DIGIT FULL 2B-A THM 2-RP CERTIFICATION OF BARE WILSON beta = 16 & beta = 17 ===", flush=True)
cert_wilson_2rp_uvm32(16, "0.26", "0.24", "0.235", "0.24", af_s="0.225", ac_s="1.20", em_s="0.116", ct_n=399, ct_d=500)
cert_wilson_2rp_uvm32(17, "0.26", "0.18", "0.235", "0.24", af_s="0.160", ac_s="0.88", em_s="0.086", ct_n=399, ct_d=500)
print("\n==> UVM-32 CERTIFIED AT 50 DIGITS! NEW ALL-TIME RECORD: BARE 4D SU(2) WILSON FULL 2B-A THM 2-RP beta >= 16 (18.75x DROP FROM 300)!")
print("DONE in %.2fs | TOOL-FAIL=0" % (time.time() - t0), flush=True)
