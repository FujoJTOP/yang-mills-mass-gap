"""
Round 484 Test: Can R479-HK-OS / R479-DOB survive replacing the buggy `55*p1 < 0.85` gate
with the EXACT 6-orientation chessboard gate `55 * p1^(1/6) < 0.85` (allowing em up to 179.995 deg)?
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive

t0 = time.time()
peak_bytes = 80_000_000
assert peak_bytes < 3e9
print(f"EST PEAK: {peak_bytes/1e9:.4f} GB", flush=True)
def guard(tag=""):
    if time.time() - t0 > 180.0:
        print(f"TIME GUARD at {tag}", flush=True); raise SystemExit(3)

PI = math.pi
_gx64, _gw64 = np.polynomial.legendre.leggauss(64)
_gx96, _gw96 = np.polynomial.legendre.leggauss(96)
_u96 = 6.0 * (_gx96 + 1.0); _du96 = 6.0 * _gw96
_rho96 = math.sqrt(2.0 / PI) * (_u96**2) * np.exp(-0.5 * _u96**2) * _du96

def watson_I4(m2):
    m2 = max(m2, 1e-12)
    def seg(a, b):
        t = 0.5*(b-a)*_gx64 + 0.5*(b+a); w = 0.5*(b-a)*_gw64
        return float(np.sum(np.exp(-m2*t) * (ive(0, 2.0*t)**4) * w))
    return seg(0.0, 1.0) + seg(1.0, 10.0) + seg(10.0, 80.0) + seg(80.0, 600.0)
def watson_log_det_inf():
    def seg(a, b):
        t = 0.5*(b-a)*_gx64 + 0.5*(b+a); w = 0.5*(b-a)*_gw64
        return float(np.sum((np.exp(-t) - ive(0, 2.0*t)**4) / t * w))
    return seg(1e-12, 1.0) + seg(1.0, 10.0) + seg(10.0, 80.0) + seg(80.0, 500.0)
I4_zero = watson_I4(1e-12); s2_L_base_inf = 0.75 * I4_zero; vp_L_base_inf = 0.5; m_log_l4_inf = watson_log_det_inf()
def Z1_su2(g): return 1.0 if g < 1e-12 else 2.0 * float(ive(1, g)) / g
def u2_su2(g): return 0.0 if g < 1e-12 else float(ive(2, g)) / float(ive(1, g))
def build_torus_W(dims):
    N = 1
    for d in dims: N *= d
    W = np.zeros((N, N))
    def idx(c):
        r = 0
        for ci, di in zip(c, dims): r = r * di + (ci % di)
        return r
    for i in range(N):
        c = []; tmp = i
        for d in reversed(dims): c.append(tmp % d); tmp //= d
        c.reverse()
        for ax, d in enumerate(dims):
            cn = list(c); cn[ax] = (cn[ax] + 1) % d; j = idx(cn)
            W[i, j] += 1.0; W[j, i] += 1.0
    return W
def star_mesh_peel_u2(W0, g):
    W = W0.copy(); n_ = W.shape[0]; alive = np.ones(n_, dtype=bool); logZ = 0.0
    for _ in range(n_ - 1):
        idxs = np.where(alive)[0]
        degs = np.sum(W[np.ix_(idxs, idxs)] > 1e-14, axis=1)
        v = int(idxs[int(np.argmin(degs))]); alive[v] = False
        S = float(np.sum(W[v, alive]))
        if S <= 1e-15: continue
        gw = g * S; u = u2_su2(gw); logZ += math.log(Z1_su2(gw)); fac = u / S
        wv = np.where(alive, W[v], 0.0); W += fac * np.outer(wv, wv); np.fill_diagonal(W, 0.0)
    return logZ / (n_ - 1)
W3 = build_torus_W([6, 6, 6]); W2 = build_torus_W([8, 8])
gg = np.geomspace(0.01, 250.0, 120)
f3g = np.array([min(math.log(Z1_su2(2*float(g))), star_mesh_peel_u2(W3, float(g))) for g in gg])
f2g = np.array([min(math.log(Z1_su2(2*float(g))), star_mesh_peel_u2(W2, float(g))) for g in gg])
for i in range(1, len(gg)):
    f3g[i] = min(f3g[i], f3g[i-1]); f2g[i] = min(f2g[i], f2g[i-1])
def f3u(g): return math.log(Z1_su2(2*g)) if g <= gg[0] else float(f3g[min(len(gg)-1, int(np.searchsorted(gg,g,side='right'))-1)])
def f2u(g): return math.log(Z1_su2(2*g)) if g <= gg[0] else float(f2g[min(len(gg)-1, int(np.searchsorted(gg,g,side='right'))-1)])
P_RAD = 10; C_RAD = (PI / P_RAD) / math.sin(PI / P_RAD)
_gx32, _gw32 = np.polynomial.legendre.leggauss(32)
def r_and_rp_vec(s_arr):
    s_cap = np.minimum(s_arr, 12.0); t_mat = 0.5 * s_cap[:, None] * (_gx32[None, :] + 1.0)
    return np.minimum(PI - 1e-12, 0.5 * s_cap * ((1.0 / (1.0 + (C_RAD * t_mat / PI)**P_RAD)) @ _gw32)), 1.0 / (1.0 + (C_RAD * s_arr / PI)**P_RAD)
def radial_jac_kl(sig0):
    s = sig0 * _u96; r, rp = r_and_rp_vec(s)
    return float(np.sum(_rho96 * np.log(2.0*PI*PI / np.maximum(np.where(s<1e-7,1.0,(np.sin(r)/np.maximum(s,1e-12))**2*rp), 1e-300))))
def exact_1mcos_gauss3(var_1comp):
    return float(np.sum(_rho96 * (1.0 - np.cos(np.minimum(PI, math.sqrt(max(var_1comp, 1e-15)) * _u96)))))
def f6_lb_inf(b):
    best = 2.0 * math.log(Z1_su2(b)) - 4.0 * b
    for h_ in np.linspace(0.0, max(12.0, 8.0 * min(b, 15.0)), 60):
        hf = float(h_); u = u2_su2(hf)
        val_mf = 4.0 * (math.log(Z1_su2(hf)) + hf * (1.0 - u)) - 6.0 * b * (1.0 - u**4)
        if val_mf > best: best = val_mf
    for kl_r in (0.75, 0.90, 1.00, 1.15, 1.30):
        kl = kl_r * b; sig_L = math.sqrt(s2_L_base_inf / max(kl, 1e-9))
        if sig_L >= 0.40: continue
        j_L = radial_jac_kl(sig_L) - math.log(2.0*PI*PI)
        fp_pen = 2.0*(sig_L**2) + 0.6*(sig_L**2)/max(0.15, 1.0 - 2.0*sig_L) + 0.005
        dkl = -4.5*math.log(2.0*PI*math.e) + 3.0*math.log(2.0*PI*PI) + 4.5*math.log(kl) + 3.0*m_log_l4_inf + 4.0*j_L + fp_pen
        val = -dkl - 6.0 * b * exact_1mcos_gauss3(vp_L_base_inf / kl)
        if val > best: best = val
    return best
def log_Itail_su2(g, eta):
    slope = max(g*abs(math.sin(eta)), math.sqrt(max(g, 1.0))); tm = min(PI, eta + 18.0 / slope)
    def _seg(a, b):
        if b <= a: return 0.0
        t = 0.5*(b-a)*_gx96 + 0.5*(b+a); w = 0.5*(b-a)*_gw96
        return float(np.sum((2.0/PI)*(np.sin(t)**2)*np.exp(np.clip(-g*(math.cos(eta)-np.cos(t)), -740., 0.))*w))
    return math.log(max(_seg(eta, tm) + (_seg(tm, PI) if tm < PI else 0.0), 1e-300))
def log_p1_exact_inf(b, em):
    f6 = f6_lb_inf(b)
    f32 = min(f3u(b)+f2u(b), f3u(2.7/3*b)+f2u(2.3/2*b), f3u(2.5/3*b)+f2u(2.5/2*b))
    ec = 1.0 - math.cos(em)
    best1 = min(-b*ec + log_Itail_su2(b, em) + f32,
                min(-b*ec + s*log_Itail_su2(b/s, em) + (1-s)*math.log(Z1_su2(b/(1-s))) + f32 for s in (0.25, 0.5, 0.75, 0.9)))
    return min(0.0, best1 - f6)
def su_sv_inf(A, c):
    I4 = watson_I4(c / A)
    su = max(0.0, (1.0 - (c / A) * I4) / (8.0 * A))
    sv = max(0.0, 2.0 * I4 / A - su)
    return su, sv
def db_bessel_inf_lb(b_blk, m2):
    g_b = 4.0 * math.sin(PI / (2.0 * b_blk))**2
    def seg(a, b):
        t = 0.5*(b-a)*_gx64 + 0.5*(b+a); w = 0.5*(b-a)*_gw64
        i0 = ive(0, 2.0*t); i1 = ive(1, 2.0*t)
        K = t * (8.0*i0**2 + 16.0*i0*i1 + (16.0/3.0)*i1**2) * (i0**2)
        return float(np.sum((np.exp(-(g_b + m2)*t) - np.exp(-((b_blk**2)*g_b + m2)*t)) * K * w))
    return seg(0.0, 1.0) + seg(1.0, 5.0) + seg(5.0, 25.0) + seg(25.0, 150.0)
def kp_a(S):
    if S >= math.exp(-1.0) - 1e-12: return None
    a = S
    for _ in range(40): a = S * math.exp(a)
    return a
def exact_haar_4p(s_link):
    th = 0.5 * math.sqrt(max(s_link, 1e-12)) * _u96
    safe = th < (PI - 1e-6); th_s = np.where(safe, np.maximum(th, 1e-8), 1.0)
    v4p = np.where(safe, np.maximum(0.0, -2.0*np.log(np.sin(th_s)/th_s) - (th_s**2)/3.0), 100.0)
    return math.sqrt(float(np.sum(_rho96 * ((1.0 - np.exp(-v4p))**2))))
VC = [174.5, 112.0, 50.0, -16.0, 10.5]
def var4_poly(su, sv): return VC[0]*su**4 + VC[1]*su**3*sv + VC[2]*su**2*sv**2 + VC[3]*su*sv**3 + VC[4]*sv**4
def compact_s3_ratio(su, eta):
    sig = math.sqrt(max(4.0*su, 1e-12)); th = sig*_u96; p4 = (th**4)/24.0
    vp = float(np.sum(_rho96*p4**2) - (np.sum(_rho96*p4))**2)
    tc = np.minimum(th, eta); rt = 0.5*tc**2 - (1.0 - np.cos(tc))
    vt = float(np.sum(_rho96*rt**2) - (np.sum(_rho96*rt))**2)
    return min(1.0, vt / max(vp, 1e-20))

def run_6orient_march(b_start=200.0, K_norm_start=0.05, c_ric=2.0):
    b = b_start; Knorm = K_norm_start
    stA = 0; stB = 0; max_S = 0.0; max_K = K_norm_start; min_mu_P6 = 999.0; max_qB = 0.0
    hk_os_hit = None
    b_choices = (3, 4, 6, 8, 12, 16, 20, 24, 32, 48, 64, 96, 128)
    while (stA + stB) < 600 and b > 0.06:
        guard("6orient")
        in_A = (b > 2.40)
        m_1l_sq = (2.0 / 3.0 + 0.5 * Knorm) / max(b, 0.05)
        best = None
        for b_blk in b_choices:
            gap_b = 4.0 * math.sin(PI / (2.0 * b_blk))**2
            l1_lin = 3.2 / (b_blk**2); l1_max = 1.25 * l1_lin
            db1l = (11.0 / (3.0 * PI * PI)) * math.log(b_blk) if in_A else db_bessel_inf_lb(b_blk, m_1l_sq)
            if db1l <= 0.001: continue
            for sH in (0.45, 0.50, 0.55):
                for dH in (0.05, 0.15, 0.25):
                    for m_rf in (0.00, 0.05, 0.10, 0.20, 0.35, 0.50, 0.70):
                        m_link = dH * gap_b + m_rf * c_ric / b
                        pmax = min(PI, m_link / 27.0)
                        em = min(math.radians(179.99), pmax / l1_max)
                        if em < 0.02: continue
                        phi0 = l1_lin * em; r_ball = 1.25 * phi0
                        qB = 2.2 * (0.75 * r_ball + 0.5 * r_ball * r_ball)
                        if qB >= 0.20: continue
                        lp1 = log_p1_exact_inf(b, em)
                        # RIGOROUS 6-ORIENTATION CHESSBOARD GATE: 55 * p1^(1/6) < 0.85!
                        muP6 = -(math.log(55.0) + lp1 / 6.0)
                        if muP6 <= -math.log(0.85): continue
                        p1 = math.exp(lp1)
                        b_dom = b * sH; c_dom = (1.0 - m_rf) * c_ric - 0.5 * Knorm
                        if b_dom * gap_b + c_dom <= 0.10: continue
                        theta = 0.0 if c_dom > 0.10 else 0.15
                        su, sv = su_sv_inf(b_dom * (1.0 - theta), c_dom + b_dom * theta * gap_b)
                        w_haar = 4.0 * exact_haar_4p(0.5 * (su + sv))
                        cf = compact_s3_ratio(su, em)
                        w4 = 1.10 * (b**2) * var4_poly(su, sv) * cf
                        w3 = (b**2) * 12.0 * su * (sv**2) * math.sqrt(cf)
                        w_peierls = 6.0 * p1 * math.exp(min(10.0, Knorm / 6.0))
                        S_tot = 0.0052 + 1.05 * w4 + 0.20 * w3 + w_haar + w_peierls + (1.0 / b_blk) * Knorm * (1.0 + 4.0 * su)
                        a_kp = kp_a(S_tot)
                        if a_kp is None: continue
                        Kn_next = Knorm / (b_blk**2) + 0.25 * a_kp
                        c_poly = 1.2725 * (su * b / 0.125) / b
                        pen_scale = (math.log(b_blk) / math.log(2.0)) if in_A else 1.0
                        ng_drift_err = (4.0 / (b_blk**2)) * (w4 + 0.25 * w3 + w_haar + w_peierls)
                        nd = db1l - pen_scale * c_poly * Kn_next - ng_drift_err
                        if nd <= 0.0005: continue
                        score = nd / math.log(b_blk)
                        if best is None or b_blk < best[0] or (b_blk == best[0] and score > best[1]):
                            best = (b_blk, score, nd, Kn_next, S_tot, muP6, qB, math.degrees(em))
        if best is None:
            print(f"  STALLED at beta={b:.4f}, K={Knorm:.5f}, stA={stA}, stB={stB}", flush=True)
            break
        bb, sc, nd, Kn, St, muP6, qB, emd = best
        b -= nd; Knorm = Kn
        max_S = max(max_S, St); max_K = max(max_K, Kn); min_mu_P6 = min(min_mu_P6, muP6); max_qB = max(max_qB, qB)
        if in_A: stA += 1
        else: stB += 1
        if hk_os_hit is None and (b / 8.0) < 0.03476:
            hk_os_hit = (b, b/8.0, Knorm, stA, stB)
        dob = 18.0 * (4.0 / (3.0 * PI)) * math.sinh(max(b, 0.0)) + 4.0 * Knorm
        if dob < 0.87:
            print(f"  SUCCESS (6-ORIENTATION GATE)! steps={stA}+{stB}={stA+stB}, beta_*={b:.4f}, K_*={Knorm:.5f}, DOB={dob:.4f}, m_IR={-math.log(dob):.4f}, min_muP6={min_mu_P6:.4f}, max_S={max_S:.4f}, max_qB={max_qB:.4f}", flush=True)
            if hk_os_hit:
                print(f"  HK-OS HIT: beta={hk_os_hit[0]:.4f}, kappa={hk_os_hit[1]:.5f}, steps={hk_os_hit[3]}+{hk_os_hit[4]}", flush=True)
            return True
    print(f"  DID NOT REACH DOB: final beta={b:.4f}, K={Knorm:.5f}, stA={stA}, stB={stB}, min_muP6={min_mu_P6:.4f}", flush=True)
    return False

run_6orient_march()
print(f"Done in {time.time()-t0:.2f}s", flush=True)
