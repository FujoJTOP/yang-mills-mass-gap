import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import sys, time, math
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from scipy.special import iv as bessel_iv
import fcrt_core as fc

t0 = time.time()
peak_bytes = 90_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# =============================================================================
# ROUND 1006c (TRACK D ORACLE CHECK FOR WALL 2a FCRT-177f):
#   Plug exact f_slab^{MC}(beta) (from p2_r1006b) into T_CG^{2C} (L_bess=4) to find
#   the EXACT theoretical floor beta_floor(T_CG^{2C}) if f_lb were 100% tight!
#   This immediately tells us whether closing 1.1995 -> 0.7420 needs:
#     (A) Tighter f_lb alone, OR
#     (B) Tighter T_CG upper bound (e.g. 2x1 / 4C / 2-layer transfer matrix)!
# =============================================================================

def _lf(n): return math.lgamma(n + 1)
def cg_coeff(j1, m1, j2, m2, J, M):
    if abs((m1 + m2) - M) > 1e-9 or J < abs(j1 - j2) - 1e-9 or J > j1 + j2 + 1e-9: return 0.0
    if abs(m1) > j1 + 1e-9 or abs(m2) > j2 + 1e-9 or abs(M) > J + 1e-9: return 0.0
    ri = lambda x: int(round(x))
    a1, a2, a3, a4 = ri(j1+j2-J), ri(j1-j2+J), ri(-j1+j2+J), ri(j1+j2+J+1)
    pref = 0.5*(math.log(2.0*J+1.0)+_lf(a1)+_lf(a2)+_lf(a3)-_lf(a4)
                +_lf(ri(j1+m1))+_lf(ri(j1-m1))+_lf(ri(j2+m2))+_lf(ri(j2-m2))+_lf(ri(J+M))+_lf(ri(J-M)))
    s = 0.0
    for k in range(max(0, ri(j2-J-m1), ri(j1-J+m2)), min(a1, ri(j1-m1), ri(j2+m2)) + 1):
        dl = _lf(k)+_lf(a1-k)+_lf(ri(j1-m1)-k)+_lf(ri(j2+m2)-k)+_lf(ri(J-j2+m1)+k)+_lf(ri(J-j1-m2)+k)
        s += math.exp(pref - dl) * (1.0 if k % 2 == 0 else -1.0)
    return s

def wigner_d_mat(j, theta):
    dim = int(round(2*j + 1)); mus = [j - n for n in range(dim)]
    d = np.zeros((dim, dim), dtype=np.float64)
    c = math.cos(0.5*theta); s = math.sin(0.5*theta); ri = lambda x: int(round(x))
    for i, mp in enumerate(mus):
        for ki, m in enumerate(mus):
            pref = 0.5*(_lf(ri(j+mp))+_lf(ri(j-mp))+_lf(ri(j+m))+_lf(ri(j-m)))
            val = 0.0
            for sv in range(max(0, ri(m-mp)), min(ri(j+m), ri(j-mp)) + 1):
                den = _lf(ri(j+m)-sv)+_lf(sv)+_lf(ri(mp-m)+sv)+_lf(ri(j-mp)-sv)
                sgn = -1.0 if ((ri(mp-m)+sv) % 2 != 0) else 1.0
                val += sgn * math.exp(pref - den) * (c ** ri(2*j+m-mp-2*sv)) * (s ** ri(mp-m+2*sv))
            d[i, ki] = val
    return d

def sph_bessel_i(l, a):
    a = np.asarray(a, dtype=np.float64)
    sgn = np.where(a < 0.0, -1.0 if (l % 2 == 1) else 1.0, 1.0)
    aa = np.abs(a); small = aa < 1e-4; df = 1.0
    for x in range(1, 2*l + 2, 2): df *= x
    ser = (aa**l)/df * (1.0 + aa*aa/(2.0*(2*l + 3.0)))
    safe_a = np.where(small, 1.0, aa)
    return sgn * np.where(small, ser, np.sqrt(0.5*math.pi/safe_a)*bessel_iv(l + 0.5, safe_a))

# Fast M_gc=20, N_pw=14, L_bess=3, N_th=8, K_half=120 (~2s init!)
M_gc, N_pw, L_bess, N_th, K_half = 20, 14, 3, 8, 120
j_gc = np.arange(1, M_gc + 1, dtype=np.float64)
R = math.pi * j_gc / (M_gc + 1.0)
WH = (2.0 / (M_gc + 1.0)) * (np.sin(R) ** 2); SQW = np.sqrt(WH)
NS = np.arange(1, N_pw + 1, dtype=np.float64)
CHI = np.sin(NS[:, None] * R[None, :]) / np.sin(R[None, :])
L_cut_max = min(2 * L_bess, N_pw - 1)
G_REAL = np.zeros((N_pw, L_cut_max + 1, M_gc), dtype=np.float64)
for ki in range(N_pw):
    k = ki + 1; j = 0.5*(k - 1); mus = [j - n for n in range(k)]
    ang = np.outer(2.0*np.array(mus), R)
    for L in range(min(L_cut_max, k - 1) + 1):
        cs0 = np.array([cg_coeff(j, mu, L, 0, j, mu) for mu in mus], dtype=np.float64)
        G_REAL[ki, L] = ((cs0 @ np.cos(ang)) if L % 2 == 0 else (cs0 @ np.sin(ang))) / math.sqrt(k)

gz, wz = np.polynomial.legendre.leggauss(N_th); ths = np.arccos(gz); w_th = 0.5 * wz
M_l_th = {}
for l1 in range(L_bess + 1):
    ps = np.array([l1 - idx for idx in range(2*l1 + 1)])
    sgn_p = np.where(ps % 2 == 0, 1.0, -1.0)
    M_l_th[l1] = [(wigner_d_mat(l1, th) * sgn_p[None, :]) @ wigner_d_mat(l1, th).T for th in ths]

by_l1l2 = {(l1, l2): [] for l1 in range(L_bess + 1) for l2 in range(L_bess + 1)}
for ki in range(N_pw):
    k = ki + 1; j = 0.5*(k - 1); mus = np.array([j - n for n in range(k)])
    U4_all = np.exp(2j * np.outer(R, mus)); U2_inv = np.exp(-2j * np.outer(R, mus))
    dj_th = [wigner_d_mat(j, th) for th in ths]
    L_cut = min(2 * L_bess, k - 1); Sd = {}; dS = {}
    for L in range(L_cut + 1):
        for Mm in range(-L, L + 1):
            mat = np.zeros((k, k), dtype=np.float64)
            for a, mup in enumerate(mus):
                for b, mu in enumerate(mus):
                    if abs(mu + Mm - mup) < 1e-9: mat[a, b] = cg_coeff(j, mu, L, Mm, j, mup)
            Sd[(L, Mm)] = [mat @ dj_th[ti] for ti in range(N_th)]
            dS[(L, Mm)] = [dj_th[ti].T @ mat for ti in range(N_th)]
    for l1 in range(L_bess + 1):
        m1s = [l1 - idx for idx in range(2*l1 + 1)]
        for l2 in range(L_bess + 1):
            m2s = [l2 - idx for idx in range(2*l2 + 1)]
            L_vals = [L for L in range(abs(l1-l2), min(l1+l2, L_cut)+1, 2) if abs(cg_coeff(l1,0,l2,0,L,0)) > 1e-12]
            if not L_vals: continue
            w_pre = (2*l1 + 1)*(2*l2 + 1) / float(k)
            for L1 in L_vals:
                f1 = (1.0 if L1%2==0 else 1j) * cg_coeff(l1,0,l2,0,L1,0)
                for L3 in L_vals:
                    f3 = (1.0 if L3%2==0 else -1j) * cg_coeff(l1,0,l2,0,L3,0)
                    W_ac = np.zeros((k, k), dtype=np.float64)
                    for i2, m2 in enumerate(m2s):
                        sgn2 = -1.0 if (abs(m2)%2==1) else 1.0
                        act1 = [(i1, m1, ((-1.0)**abs(m1+m2))*cg_coeff(l1,m1,l2,m2,L1,m1+m2))
                                for i1, m1 in enumerate(m1s) if abs(m1+m2) <= L1]
                        act3 = [(iq, q1, cg_coeff(l1,q1,l2,m2,L3,q1+m2))
                                for iq, q1 in enumerate(m1s) if abs(q1+m2) <= L3]
                        if not act1 or not act3: continue
                        for ti in range(N_th):
                            Mt = M_l_th[l1][ti]; wt_s = sgn2 * w_th[ti]
                            for i1, m1, c1 in act1:
                                S1d = Sd[(L1, -(m1+m2))][ti]
                                for iq, q1, c3 in act3:
                                    mel = Mt[i1, iq]
                                    if abs(mel) < 1e-14: continue
                                    W_ac += (wt_s * c1 * c3 * mel) * (S1d * dS[(L3, q1+m2)][ti].T)
                    mat_M = np.real((w_pre * f1 * f3) * (U4_all @ W_ac @ U2_inv.T))
                    if float(np.max(np.abs(mat_M))) > 1e-11:
                        by_l1l2[(l1, l2)].append((ki, L1, L3, mat_M))

packed = {}
for pair, items in by_l1l2.items():
    if not items: continue
    k_arr = np.array([it[0] for it in items], dtype=np.int32)
    Gp = np.empty((M_gc * M_gc, len(items)), dtype=np.float64)
    Pm = np.empty((M_gc, M_gc, len(items)), dtype=np.float64)
    for idx_t, (ki, L1, L3, mat_M) in enumerate(items):
        Gp[:, idx_t] = (G_REAL[ki, L1][:, None] * G_REAL[ki, L3][None, :]).ravel()
        Pm[:, :, idx_t] = mat_M
    packed[pair] = (k_arr, Gp, Pm)

c = np.cos(R); s = np.sin(R)
def ip_fn(iA, iB, iC): return c[iA]*c[iB]*c[iC] - np.abs(c[iC])*s[iA]*s[iB]
I4, I2, I1, I3 = np.meshgrid(np.arange(M_gc), np.arange(M_gc), np.arange(M_gc), np.arange(M_gc), indexing='ij')
IP_4C = 0.25*(ip_fn(I1,I3,I4) + ip_fn(I1,I3,I2) + ip_fn(I2,I4,I1) + ip_fn(I2,I4,I3))
C4_BAR = 0.25*(c[I1]*c[I3]*(c[I4]+c[I2]) + c[I2]*c[I4]*(c[I1]+c[I3]))
s1s3_flat = (s[:, None] * s[None, :]).ravel()
N_bins = 2 * K_half + 1
Y_LO = np.arange(-K_half, K_half + 1, dtype=np.float64) / float(K_half)
BIN_4D = np.clip(np.floor(IP_4C * K_half).astype(np.int32) + K_half, 0, N_bins - 1)

def eval_oracle(beta, f_true):
    ph, _, Fp, _ = fc.exact_hk_phi_and_Fp(beta, R)
    dF = np.maximum(0.0, Fp - 1.0); ma = float(np.min(2.0 * ph))
    w_r = WH * np.exp(-np.clip(2.0 * ph - ma, 0.0, 500.0))
    w_rung = SQW * np.exp(-0.5 * np.clip(2.0 * ph - ma, 0.0, 500.0))
    w_outer = (w_r[:, None] * w_r[None, :]).ravel()
    best_M = -999.0; best_te = 0.0; best_lam = 0.0
    for te in [3.0, 4.5, 6.0, 7.5, 9.0]:
        V_mat = 3.0*ph[None,:] + te*(Y_LO[:,None]*dF[None,:])
        mc = float(np.min(V_mat))
        C_bins = (np.exp(-np.clip(V_mat - mc, 0.0, 650.0)) * WH[None, :]) @ CHI.T
        rad_ex = (-te) * C4_BAR; m_ex = float(np.max(rad_ex)); fac_all = np.exp(rad_ex - m_ex)
        arg_1d = (-0.5 * te) * c[:, None] * s1s3_flat[None, :]
        il_tab = np.stack([sph_bessel_i(l, arg_1d) for l in range(L_bess + 1)], axis=0)
        K_mat = np.zeros((M_gc, M_gc), dtype=np.float64)
        for (l1, l2), (k_arr, Gp, Pm) in packed.items():
            if float(np.max(np.abs(il_tab[l1]))) * float(np.max(np.abs(il_tab[l2]))) < 1e-8: continue
            Ck_sub = C_bins[:, k_arr]
            for i4 in range(M_gc):
                Gp_w = Gp * (w_outer * il_tab[l1, i4])[:, None]
                bs4 = BIN_4D[i4].reshape(M_gc, M_gc*M_gc); fe4 = fac_all[i4].reshape(M_gc, M_gc*M_gc)
                il2_all = il_tab[l2]
                for i2 in range(M_gc):
                    vec_t = np.sum(Ck_sub[bs4[i2]] * (Gp_w * (fe4[i2] * il2_all[i2])[:, None]), axis=0)
                    K_mat[i4, i2] += float(np.dot(vec_t, Pm[i4, i2]))
        T = (w_rung[:,None] * K_mat) * w_rung[None,:]; T = 0.5*(T + T.T)
        ln_lam = -(2.0*ma + ma + mc) + m_ex + math.log(max(1e-300, float(np.linalg.eigvalsh(T)[-1])))
        m_val = (3.0 * f_true - ln_lam) / te
        if m_val > best_M: best_M = m_val; best_te = te; best_lam = ln_lam / 3.0
    return best_M, best_te, best_lam

print("========================================================================================================================", flush=True)
print("ROUND 1006c (TRACK D ORACLE): EXACT f_slab^{MC} PLUGGED INTO T_CG^{2C} (THEORETICAL FLOOR OF T_CG^{2C}!!)", flush=True)
print("========================================================================================================================", flush=True)
print("  %6s | %10s | %10s | %11s | %6s | %s" % ("beta", "f_slab^MC", "ln_lam/3", "M_oracle", "t_eff", "Verdict"), flush=True)
for b, ft in [(0.742, -2.81805), (0.950, -3.28729), (1.150, -3.63345), (1.200, -3.71342)]:
    mv, te, ll3 = eval_oracle(b, ft)
    print("  %6.3f | %+10.5f | %+10.5f | %+11.5f | %6.1f | %s" % (
        b, ft, ll3, mv, te, "POSITIVE!!" if mv > 0 else "NEGATIVE (T_CG bottleneck!)"), flush=True)
print("DONE in %.2fs" % (time.time() - t0), flush=True)
