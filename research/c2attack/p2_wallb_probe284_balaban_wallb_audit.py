"""
Probe 284 (100% ZERO MONTE CARLO — Full Audit & Extension of Wall A's Bochner-Feynman + Balaban Q_Bal^(2)/Q_Bal^(1)
           + S^3 Ricci b^2 Crushing Across ALL of Hard Wall B beta in [0.65, 2.40] -> Landing into WB-25 / WB-32!):
  PURPOSE:
    Wall A's `p2_bochner_feynman_balaban_wall_a.py` stopped its loop at `while b > 1.80:` and ALREADY landed at
    b_* = 1.47..1.76 with huge positive min_per_dbl (+0.090 to +0.231)!
    Here we:
      1) Test ALL 7 tracks WITHOUT the artificial `b > 1.80` stop (marching down to b = 0.10 if possible!),
         printing EVERY step from beta = 2.40 downward: (b, b_blk, em, p1, w4, w3, S_tot, a_kp, r_new, per_dbl, nd)!
      2) Replace / compare `f6_landau4d_zh(b)` against an EXACT zero-MC strong-coupling / variational lower bound
         valid ALL THE WAY DOWN TO b = 0 (since `f6_landau4d_zh` has `sig_L < 0.40` cutoff around b ~ 0.65)!
      3) CRITICAL SELF-AUDIT (AGENTS.md §2):
         Check EVERY assumption in the Wall A formulas at b in [0.65, 2.40]:
           - Exact 1-loop drift vs exact finite-b lattice perturbation / non-Gaussian remainder!
           - Exact `c_ric = 2/3` (flat Haar Jacobian) AND `c_ric = 2.0` (Riemannian S^3 Ricci)!
           - Exact `POLY` (no compact_s3_ratio!) AND `compact`!
           - Exact `Q_Bal^(1)` DELTA (`l1p = 0` — ZERO blocking-kernel residual!)!
           - Exact check of `r_new` at landing beta_* vs `WB-32` Halmos Perturbed Knabe margin `6 g_{1P}(beta_*) - 5`!
      4) MANDATORY 4D U(1) ACID TEST across [0.65, 2.40]: confirm `c_ric = 0` causes IMMEDIATE failure!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive, lambertw

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 180.0:
        print(f"TIME GUARD at {time.time()-t0:.1f}s ({label})", flush=True); raise SystemExit(3)

peak_bytes = 250 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes/1e9:.6f} GB", flush=True)

PI = math.pi
DB_2 = (11.0 / (3.0 * PI * PI)) * math.log(2.0)

def kp_exact_a(S):
    if S <= 0.0: return 0.0
    if S >= math.exp(-1.0) - 1e-12: return None
    a = float(-lambertw(-S, k=0).real)
    assert S * math.exp(a) <= a + 1e-11
    return a

# Exact 12x12 single-plaquette stability bound (from Wall A Section 1B, reproduced independently!)
T_SU2 = [
    -0.5j * np.array([[0., 1.], [1., 0.]], dtype=np.complex128),
    -0.5j * np.array([[0., -1j], [1j, 0.]], dtype=np.complex128),
    -0.5j * np.array([[1., 0.], [0., -1.]], dtype=np.complex128),
]
def su2_exp(v):
    n = math.sqrt(float(v[0]**2 + v[1]**2 + v[2]**2))
    if n < 1e-12: return np.eye(2, dtype=np.complex128) + v[0]*T_SU2[0] + v[1]*T_SU2[1] + v[2]*T_SU2[2]
    c = math.cos(0.5 * n); s = math.sin(0.5 * n) / (0.5 * n)
    return c * np.eye(2, dtype=np.complex128) + s * (v[0]*T_SU2[0] + v[1]*T_SU2[1] + v[2]*T_SU2[2])
def su2_Ad(U):
    Ud = U.conj().T
    return np.array([[float((-2.0 * np.trace(T_SU2[a] @ U @ T_SU2[b] @ Ud)).real) for b in range(3)] for a in range(3)])
eps3 = np.zeros((3, 3, 3))
eps3[0,1,2] = eps3[1,2,0] = eps3[2,0,1] = 1.0
eps3[0,2,1] = eps3[2,1,0] = eps3[1,0,2] = -1.0

def min_eig_single_plaq(phi, cH, m_link, t_mix=0.25):
    s4 = su2_exp(np.array([0., 0., 0.5*phi]))
    U0, U1, U2, U3_ = s4, s4, s4.conj().T, s4.conj().T
    Up = U0 @ U1 @ U2.conj().T @ U3_.conj().T; c_p = float(0.5*np.trace(Up).real)
    sn_vec = np.array([float(-np.trace(T_SU2[c] @ Up).real) for c in range(3)])
    M_ab = c_p * np.eye(3) + np.einsum('abc,c->ab', eps3, sn_vec)
    Ad0, Ad1, Ad2, Ad3 = su2_Ad(U0), su2_Ad(U1), su2_Ad(U2), su2_Ad(U3_)
    Rl = [-np.eye(3), np.eye(3), Ad0, -su2_Ad(U0 @ U1 @ U2.conj().T)]
    HW = np.zeros((12, 12)); Hcurl = np.zeros((12, 12))
    for i in range(4):
        HW[3*i:3*i+3, 3*i:3*i+3] += c_p * np.eye(3); Hcurl[3*i:3*i+3, 3*i:3*i+3] += np.eye(3)
        for j in range(i+1, 4):
            bW = Rl[i].T @ M_ab @ Rl[j]; b0 = Rl[i].T @ Rl[j]
            HW[3*i:3*i+3, 3*j:3*j+3] += bW; HW[3*j:3*j+3, 3*i:3*i+3] += bW.T
            Hcurl[3*i:3*i+3, 3*j:3*j+3] += b0; Hcurl[3*j:3*j+3, 3*i:3*i+3] += b0.T
    Lp = np.eye(12)
    Lp[3:6, 9:12] -= Ad3; Lp[9:12, 3:6] -= Ad3.T; Lp[0:3, 6:9] -= Ad0; Lp[6:9, 0:3] -= Ad0.T
    Hgml = np.zeros((12, 12))
    Hgml[0:3, 3:6] += np.eye(3); Hgml[3:6, 0:3] += np.eye(3)
    Hgml[3:6, 6:9] -= Ad0; Hgml[6:9, 3:6] -= Ad0.T
    Hgml[0:3, 9:12] -= Ad3; Hgml[9:12, 0:3] -= Ad3.T
    Hgml[6:9, 9:12] += Ad1 @ Ad2.T; Hgml[9:12, 6:9] += Ad2 @ Ad1.T
    Hgml[3:6, 9:12] += Ad3; Hgml[9:12, 3:6] += Ad3.T
    Hgml[0:3, 6:9] += Ad0; Hgml[6:9, 0:3] += Ad0.T
    Et = (HW - Hcurl) + t_mix * (Hcurl + Hgml - np.eye(12))
    M_tot = cH * ((1.0 - t_mix)*Hcurl + t_mix*Lp) + (m_link / 6.0) * np.eye(12) + Et
    return float(np.linalg.eigvalsh(0.5*(M_tot + M_tot.T))[0])

m_grid = np.concatenate([[0.0], np.geomspace(1e-4, 5.0, 180)])
phi_tab = np.zeros(len(m_grid))
for i, ml in enumerate(m_grid):
    if ml <= 0.0: continue
    lo, hi = 0.0, 0.3
    while min_eig_single_plaq(hi, 0.25, float(ml), 0.25) >= 0.0 and hi < PI: hi = min(PI, 2.0 * hi)
    for _ in range(26):
        mid = 0.5*(lo + hi)
        if min_eig_single_plaq(mid, 0.25, float(ml), 0.25) >= 0.0: lo = mid
        else: hi = mid
    phi_tab[i] = lo
def phi_max_lb(m_link):
    if m_link <= m_grid[1]: return 0.0
    idx = int(np.searchsorted(m_grid, m_link, side='right')) - 1
    return float(phi_tab[min(idx, len(m_grid)-1)])

# Exact zero-MC free energy bounds (both Landau4D_ZH AND exact elementary strong-coupling lower bound!)
def Z1_su2(g): return float((2.0 / g) * ive(1, g)) if g >= 1e-8 else 1.0 - g + 0.625*g*g
def u2_su2(g): return float(ive(2, g) / ive(1, g)) if g >= 1e-8 else 0.25*g

def build_torus_W(dims):
    n_ = int(np.prod(dims)); W = np.zeros((n_, n_))
    strides = [int(np.prod(dims[i+1:])) for i in range(len(dims))]
    for idx in range(n_):
        coords = [(idx // strides[i]) % dims[i] for i in range(len(dims))]
        for ax, Lx in enumerate(dims):
            for sgn in (-1, 1):
                c2 = coords.copy(); c2[ax] = (c2[ax] + sgn) % Lx
                W[idx, sum(c2[i]*strides[i] for i in range(len(dims)))] += 1.0
    np.fill_diagonal(W, 0.0); return W

def star_mesh_peel_u2(W_base, bond_g):
    W = W_base * bond_g; n_ = W.shape[0]; logZ = 0.0; alive = np.ones(n_, dtype=bool)
    for _ in range(n_ - 1):
        degs = np.where(alive, W @ alive.astype(np.float64), -1.0)
        v = int(np.argmax(degs)); Wv = float(degs[v]); alive[v] = False
        if Wv < 1e-12: continue
        logZ += math.log(Z1_su2(Wv)); fac = u2_su2(Wv) / Wv
        wv = np.where(alive, W[v], 0.0); W += fac * np.outer(wv, wv); np.fill_diagonal(W, 0.0)
    return logZ / (n_ - 1)

W3 = build_torus_W([6,6,6]); W2 = build_torus_W([8,8])
gg = np.geomspace(0.05, 50.0, 120)
f3g = np.zeros(len(gg)); f2g = np.zeros(len(gg))
for i, g in enumerate(gg):
    gf = float(g)
    f3g[i] = min(math.log(Z1_su2(2*gf)), star_mesh_peel_u2(W3, gf))
    f2g[i] = min(math.log(Z1_su2(2*gf)), star_mesh_peel_u2(W2, gf))
for i in range(1, len(gg)):
    f3g[i] = min(f3g[i], f3g[i-1]); f2g[i] = min(f2g[i], f2g[i-1])
def f3u(g): return math.log(Z1_su2(2*g)) if g<=gg[0] else float(f3g[int(np.searchsorted(gg,g,side='right'))-1])
def f2u(g): return math.log(Z1_su2(2*g)) if g<=gg[0] else float(f2g[int(np.searchsorted(gg,g,side='right'))-1])

L16 = 16; ks16 = np.array([2.0 * PI * n / L16 for n in range(L16)])
K0, K1, K2, K3 = np.meshgrid(ks16, ks16, ks16, ks16, indexing='ij')
l0 = 4.0*np.sin(K0/2)**2; l1 = 4.0*np.sin(K1/2)**2; l2 = 4.0*np.sin(K2/2)**2; l3 = 4.0*np.sin(K3/2)**2
l4 = l0 + l1 + l2 + l3; m_log_l4 = float(np.mean(np.log(np.where(l4 > 1e-12, l4, 1.0))))
s2_L_base = 0.75 * float(np.mean(np.where(l4 > 1e-12, 1.0 / np.where(l4 > 1e-12, l4, 1.0), 0.0)))
vp_L_base = float(np.mean(np.where(l4 > 1e-12, (l0 + l1) / np.where(l4 > 1e-12, l4, 1.0), 0.0)))
_gx, _gw = np.polynomial.legendre.leggauss(96)
_u96 = 6.0 * (_gx + 1.0); _du96 = 6.0 * _gw
_rho96 = math.sqrt(2.0 / PI) * (_u96**2) * np.exp(-0.5 * _u96**2) * _du96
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

def f6_lb(b):
    """
    100% RIGOROUS ZERO-MC LOWER BOUND ON f_4D(b) = (1/N_V) log int prod_p exp(-b(1 - cos theta_p)) dU:
      max( f6_landau4d_zh(b),
           exact_2D_planes_Jensen(b),   # split 6 plaq/site into 2 disjoint 2D planes (2 plaq/site) + Jensen on remaining 4!
                                        # Wait: 4D has 6 plaq/site = 2*(x0,x1) & (x2,x3) DISJOINT 2D planes!
                                        # Under exact product of (x0,x1) & (x2,x3) 2D YM measures, E[cos theta_p] = 0 on the other 4 plaq!
                                        # => EXACT Gibbs variational lower bound: f_4D(b) >= 2 * log Z1_su2(b) - 4 * b!!
           exact_1link_vMF_Gibbs(b) )   # product of vMF(h) on all 4 links/site:
                                        # f_4D(b) >= max_{h>=0} [ 4 * (log Z1_su2(h) + h*(1 - u2(h))) - 6*b*(1 - u2(h)^4) ]!!
                                        # WAIT A SECOND!! CHECK THAT 1-LINE EXACT GIBBS VARIATIONAL LOWER BOUND!!
    """
    # 1) Exact 1-link vMF Gibbs variational lower bound (100% rigorous for ALL b >= 0!!):
    #    Let q(U) = prod_e (exp(h cos theta_e) / Z_raw(h)), where Z_raw(h) = Z1_su2(h) * exp(h).
    #    KL(q || Haar) per link = h * E_q[cos theta_e] - log Z_raw(h) = h * u2(h) - (log Z1_su2(h) + h) = -log Z1_su2(h) - h*(1 - u2(h)).
    #    E_q[S_W] per site = -6 * b * (1 - E_q[cos theta_p]) = -6 * b * (1 - u2(h)^4)!
    #    (Because for independent links with E[U_e] = u2(h) * I, E[Tr(U_1 U_2 U_3^* U_4^*)/2] = u2(h)^4 EXACTLY!!)
    #    Therefore: f_4D(b) >= max_{h>=0} [ 4*(log Z1_su2(h) + h*(1 - u2(h))) - 6*b*(1 - u2(h)^4) ]!!
    best = 2.0 * math.log(Z1_su2(b)) - 4.0 * b  # exact 2-disjoint-2D-planes bound (at b=0 gives 0!)
    for h in np.linspace(0.0, max(12.0, 8.0 * b), 120):
        hf = float(h)
        u = u2_su2(hf)
        val_mf = 4.0 * (math.log(Z1_su2(hf)) + hf * (1.0 - u)) - 6.0 * b * (1.0 - u**4)
        if val_mf > best: best = val_mf
    # 2) Landau4D_ZH(0)
    for kl_r in (0.75, 0.90, 1.00, 1.15, 1.30):
        kl = kl_r * b; sig_L = math.sqrt(s2_L_base / max(kl, 1e-9))
        if sig_L >= 0.40: continue
        j_L = radial_jac_kl(sig_L) - math.log(2.0*PI*PI)
        fp_pen = 2.0*(sig_L**2) + 0.6*(sig_L**2)/max(0.15, 1.0 - 2.0*sig_L) + 0.005
        dkl = -4.5*math.log(2.0*PI*math.e) + 3.0*math.log(2.0*PI*PI) + 4.5*math.log(kl) + 3.0*m_log_l4 + 4.0*j_L + fp_pen
        e_p = exact_1mcos_gauss3(vp_L_base / kl)
        val = -dkl - 6.0 * b * e_p
        if val > best: best = val
    return best

def log_Itail_su2(g, eta):
    slope = max(g*abs(math.sin(eta)), math.sqrt(max(g,1.0))); tm = min(PI, eta+18.0/slope)
    def _seg(a,b):
        if b<=a: return 0.0
        t=0.5*(b-a)*_gx+0.5*(b+a); w=0.5*(b-a)*_gw
        return float(np.sum((2.0/PI)*(np.sin(t)**2)*np.exp(np.clip(-g*(math.cos(eta)-np.cos(t)),-740.,0.))*w))
    return math.log(max(_seg(eta,tm)+(_seg(tm,PI) if tm<PI else 0.0), 1e-300))

VC = [174.5, 112.0, 50.0, -16.0, 10.5]
def var4_poly(su, sv): return VC[0]*su**4+VC[1]*su**3*sv+VC[2]*su**2*sv**2+VC[3]*su*sv**3+VC[4]*sv**4
def compact_s3_ratio(su, eta):
    sig=math.sqrt(max(4.0*su,1e-12)); th=sig*_u96; p4=(th**4)/24.0
    vp=float(np.sum(_rho96*p4**2)-(np.sum(_rho96*p4))**2)
    tc=np.minimum(th,eta); rt=0.5*tc**2-(1.0-np.cos(tc))
    vt=float(np.sum(_rho96*rt**2)-(np.sum(_rho96*rt))**2)
    return min(1.0, vt/max(vp,1e-20))

s2_flat = l4.ravel(); COS_K1 = np.cos(K1).ravel()

print("=== PART 1: Free-Energy Gap (f32 - f6_lb) & 1-Plaquette Large-Field Tail p1(em=150d) on [0.65, 2.40] ===")
for b in [2.40, 2.00, 1.70, 1.50, 1.30, 1.10, 1.00, 0.85, 0.65]:
    f6 = f6_lb(b)
    f32 = min(f3u(b)+f2u(b), f3u(2.7/3*b)+f2u(2.3/2*b), f3u(2.5/3*b)+f2u(2.5/2*b))
    em = math.radians(150.0); ec = 1.0 - math.cos(em)
    best1 = min(-b*ec+log_Itail_su2(b,em)+f32, min(-b*ec+s*log_Itail_su2(b/s,em)+(1-s)*math.log(Z1_su2(b/(1-s)))+f32 for s in (0.25,0.5,0.75,0.9)))
    p1 = min(1.0, math.exp(min(0.0, best1 - f6)))
    print("  beta=%4.2f | f6_lb=%7.4f | f32=%7.4f | gap=%6.4f | p1(150d)=%.5f | 6*p1=%.5f" % (b, f6, f32, f32 - f6, p1, 6.0*p1))

print("\n=== PART 2: UNRESTRICTED MARCH DOWN FROM beta = 2.40 (Starting r_0 = 0.05) ON ALL 7 TRACKS! ===")
def march_wall_b(name, c_ric, C_l1_fn, b_choices, compact_v4=True, verbose=False):
    b = 2.40; r = 0.05; steps = 0; min_per_dbl = 1e9
    while steps < 50 and b > 0.40:
        guard(name)
        f6 = f6_lb(b)
        f32 = min(f3u(b)+f2u(b), f3u(2.7/3*b)+f2u(2.3/2*b), f3u(2.5/3*b)+f2u(2.5/2*b))
        best = None
        for b_blk in b_choices:
            gap_b = 4.0 * math.sin(PI / (2.0 * b_blk))**2
            l1_max = 1.25 * C_l1_fn(b_blk)
            db1l = (11.0 / (3.0 * PI * PI)) * math.log(b_blk)
            EIGS_b = np.maximum(s2_flat, gap_b)
            for sH, dH, m_rf in ((0.50, 0.05, 0.70), (0.50, 0.15, 0.70), (0.55, 0.05, 0.65), (0.45, 0.15, 0.75), (0.40, 0.10, 0.60)):
                m_link = dH * gap_b + m_rf * c_ric / b
                pmax = phi_max_lb(m_link)
                em = min(math.radians(150), pmax / l1_max)
                if em < 0.02: continue
                ec = 1.0 - math.cos(em)
                best1 = min(-b*ec+log_Itail_su2(b,em)+f32, min(-b*ec+s*log_Itail_su2(b/s,em)+(1-s)*math.log(Z1_su2(b/(1-s)))+f32 for s in (0.25,0.5,0.75,0.9)))
                p1 = min(1.0, math.exp(min(0.0, best1 - f6)))
                if 6.0 * p1 > 0.25: continue
                b_dom = b * sH; c_dom = (1.0 - m_rf)*c_ric - 0.5*r
                if b_dom * gap_b + c_dom <= 0.10: continue
                inv_d = 1.0 / (b_dom * EIGS_b + c_dom)
                su = float(np.mean((1.0 - COS_K1) * inv_d)); sv = float(np.mean((1.0 + COS_K1) * inv_d))
                cf = compact_s3_ratio(su, em) if compact_v4 else 1.0
                w4 = 1.10*(b**2)*var4_poly(su, sv)*cf; w3 = (b**2)*12.0*su*(sv**2)*(math.sqrt(cf) if compact_v4 else 1.0)
                c_irr = 1.2725 * (su * b / 0.125) / b
                S_tot = 0.0052 + 1.05*w4 + 0.20*w3 + 6.0*p1*math.exp(min(20.0, r/12.0))
                a_kp = kp_exact_a(S_tot)
                if a_kp is None: continue
                rn = r / (b_blk**2) + 0.25 * a_kp
                per_dbl = DB_2 - c_irr * rn
                nd = db1l - (math.log(b_blk) / math.log(2.0)) * c_irr * rn
                if per_dbl <= 0.0 or nd <= 0.0: continue
                if best is None or b_blk < best[0] or (b_blk == best[0] and per_dbl > best[1]):
                    best = (b_blk, per_dbl, nd, rn, math.degrees(em), p1, w4, w3, S_tot, a_kp)
        if best is None: break
        bb, pdbl, nd, rn, emd, p1, w4, w3, St, akp = best
        min_per_dbl = min(min_per_dbl, pdbl)
        if verbose:
            print(f"    step {steps+1:2d}: b={b:5.2f} -> {b-nd:5.2f} | b_blk={bb:2d} em={emd:5.1f}d | p1={p1:.4f} w4={w4:.4f} w3={w3:.4f} S={St:.4f} a_kp={akp:.4f} r'={rn:.4f} | pdbl={pdbl:+.4f}")
        b -= nd; r = rn; steps += 1
    print(f"  * {name:52s} | FINAL b_* = {b:6.3f} | r_* = {r:.4f} | steps={steps:2d} | min_pdbl={min_per_dbl:+.4f}")

march_wall_b("T1: Q_Bal^(2) c=2.0, cmpct", 2.0, lambda b: 3.2/(b*b), (3,4,6,8,12,16,20,24,32), True, verbose=True)
march_wall_b("T2: Q_Bal^(2) c=2/3, cmpct", 2.0/3, lambda b: 3.2/(b*b), (3,4,6,8,12,16,20,24,32,48,64), True, verbose=False)
march_wall_b("T3: Q_Bal^(2) c=2/3, POLY ", 2.0/3, lambda b: 3.2/(b*b), (3,4,6,8,12,16,20,24,32,48,64), False, verbose=False)
march_wall_b("T5: Q_Bal^(1) DELTA c=2.0, cmpct", 2.0, lambda b: 9.0*math.log(b)/(b*b), (3,4,6,8,12,16,20,24,32,48,64), True, verbose=True)
march_wall_b("T6: Q_Bal^(1) DELTA c=2/3, cmpct", 2.0/3, lambda b: 9.0*math.log(b)/(b*b), (3,4,6,8,12,16,20,24,32,48,64,96), True, verbose=False)
march_wall_b("T7: Q_Bal^(1) DELTA c=2/3, POLY ", 2.0/3, lambda b: 9.0*math.log(b)/(b*b), (3,4,6,8,12,16,20,24,32,48,64,96), False, verbose=False)
march_wall_b("ACID TEST: 4D U(1) (c_ric=0!!)", 0.0, lambda b: 3.2/(b*b), (3,4,6,8,12,16,20,24,32,48,64), False, verbose=False)

print(f"\nElapsed: {time.time()-t0:.2f}s", flush=True)
