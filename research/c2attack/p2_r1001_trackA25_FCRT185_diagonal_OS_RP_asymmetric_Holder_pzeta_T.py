import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
import numpy as np
import fcrt_core as fc

t0 = time.time()
peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r1001 (Wave 17, Track A25): FCRT-185 [T] -- DIAGONAL OSTERWALDER-SEILER RP + ASYMMETRIC HOLDER p_zeta!", flush=True)
print("========================================================================================================", flush=True)

# Import exact FCRT-172c f_slab_lb (and compare with FCRT-172d!)
N_bz32 = 32; ks32 = 2.0 * math.pi * np.arange(N_bz32) / N_bz32
C_P1 = np.zeros((4, 4))
for kx in ks32:
    dx = 1.0 - np.exp(1j*kx); ex = np.exp(1j*kx)
    for ky in ks32:
        dy = 1.0 - np.exp(1j*ky); ey = np.exp(1j*ky)
        for kz in ks32:
            dz = 1.0 - np.exp(1j*kz); d = np.array([dx, dy, dz])
            Hk = 2.0 * np.eye(3, dtype=complex)
            for a in range(3):
                for b in range(a+1, 3):
                    v = np.zeros(3, dtype=complex); v[a] = d[b]; v[b] = -d[a]
                    Hk += np.outer(np.conj(v), v)
            Gk = np.linalg.inv(Hk); mus = [0,1,0,1]; phs = [1., ex, ey, 1.]
            for i in range(4):
                for j in range(4): C_P1[i, j] += float(np.real(Gk[mus[i], mus[j]] * phs[i] * np.conj(phs[j])))
C_P1 /= (N_bz32 ** 3)
bz32 = fc.get_3d_bz(32); mean_ln_H = bz32["mean_ln_H"]
w_P = np.array([1., 1., -1., -1.]); g_0 = C_P1[0, 0]; g_P = float(w_P @ C_P1 @ w_P)
def E4(a, b, c, d): return 9.0*C_P1[a,b]*C_P1[c,d] + 3.0*C_P1[a,c]*C_P1[b,d] + 3.0*C_P1[a,d]*C_P1[b,c]
c4_exact = -((E4(0,0,0,0)+E4(1,1,1,1))/24. + E4(0,0,1,1)/4. + (E4(0,0,0,1)+E4(1,1,0,1))/6.
             + (E4(3,3,3,3)+E4(2,2,2,2))/24. + E4(3,3,2,2)/4. + (E4(3,3,3,2)+E4(2,2,3,2))/6.
             + 0.25*(E4(0,0,3,3)+E4(0,0,2,2)+E4(1,1,3,3)+E4(1,1,2,2))
             + 0.5*(E4(0,0,3,2)+E4(1,1,3,2)+E4(0,1,3,3)+E4(0,1,2,2)) + E4(0,1,3,2)
             - sum(E4(a,3,3,3)/6.+E4(a,2,2,2)/6.+E4(a,2,3,3)/2.+E4(a,3,2,2)/2. for a in (0,1))
             - sum(E4(b,0,0,0)/6.+E4(b,1,1,1)/6.+E4(b,1,0,0)/2.+E4(b,0,1,1)/2. for b in (3,2))
             + 6.0*(C_P1[0,3]*C_P1[1,2] - C_P1[0,2]*C_P1[1,3]))
det_01 = C_P1[0,0]*C_P1[1,1] - C_P1[0,1]**2
w_12 = np.array([1., 1., 0., 0.])
det_12F = float(w_12 @ C_P1 @ w_12)*g_P - float(w_12 @ C_P1 @ w_P)**2
F_L4_c = (15.0 * (g_P ** 2)) ** 0.25
R_L4_c = 2.0 * ((120.0 * (det_01 ** 2)) ** 0.25) + ((120.0 * (det_12F ** 2)) ** 0.25)
F_L6_c = (105.0 * (g_P ** 3)) ** (1.0 / 6.0)
R_L6_c = 2.0 * ((5040.0 * (det_01 ** 3)) ** (1.0 / 6.0)) + ((5040.0 * (det_12F ** 3)) ** (1.0 / 6.0))
K6_analytic = 0.2514 + 0.5000 + 1.0667
_RG4 = np.linspace(1e-5, math.pi, 4000); _U4 = 1.0 - np.cos(_RG4)
_UG, _WUG = np.polynomial.legendre.leggauss(80)
def chi3_tail(x0): return math.erfc(x0/math.sqrt(2.0)) + math.sqrt(2.0/math.pi)*x0*math.exp(-0.5*x0*x0)

def exact_f_lb_172c(beta):
    stiff = fc.exact_hk_stiff(beta); ph4 = fc.exact_phi_beta(beta, _RG4)
    diff = ph4/stiff - _U4 - (_U4**2)/6.0
    C3_hk = float(max(4.0/45.0, float(np.max(np.where(_U4>1e-6, diff/np.where(_U4>1e-6, _U4**3, 1.0), 4.0/45.0))))) + 1e-6
    best_f = fc.pw4_trial_fslab_lb(beta)
    for r0 in [1.60, 2.20, 2.80, 3.05]:
        for sc in [0.96, 1.00, 1.04, 1.08, 1.15]:
            ct = sc*stiff; s2 = g_0/ct; sP2 = g_P/ct; x0 = r0/math.sqrt(s2)
            pt = chi3_tail(x0)
            if pt > 0.2: continue
            pb = 1.0 - pt; lp = math.log(pb)
            eq = max((1.5*math.log(1.+d)+lp)/d for d in np.geomspace(1e-12, 0.5, 50))
            up = 0.5*x0*(_UG+1.); uw = 0.5*x0*_WUG
            pu = math.sqrt(2./math.pi)*(up**2)*np.exp(-0.5*(up**2))*uw/pb; ru = up*math.sqrt(s2)
            lj = float(np.sum(pu*np.log(np.where(ru>1e-6, ru/np.sin(ru), 1.+ru*ru/6.))))
            ep = float(np.sum(pu*fc.exact_phi_beta(beta, ru)))
            eu1 = (1.5*sP2 + c4_exact/(ct**2) + K6_analytic*420.0*(s2**3))/(pb**4)
            eu2 = (0.25*((F_L4_c/math.sqrt(ct) + R_L4_c/ct)**4))/(pb**4)
            eu3 = (0.125*((F_L6_c/math.sqrt(ct) + R_L6_c/ct)**6))/(pb**4)
            fl = lp - math.log(2.*math.pi**2) + 1.5*math.log(2.*math.pi) - 1.5*(math.log(ct)+mean_ln_H) - 2.*lj + eq - 2.*ep - stiff*(eu1 + eu2/6. + C3_hk*eu3)
            if fl > best_f: best_f = fl
    return best_f

def lin_cap_vec(beta, r_arr, d0):
    ph = fc.exact_phi_beta(beta, r_arr)
    ph0, dp0, _, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    return np.where(r_arr <= d0, ph, ph0 + dp0*(r_arr - d0))

def kp_2sp(pL, pP, D_LL, D_LP, D_PL, D_PP):
    aL, aP = 0.01, 0.01
    for _ in range(80):
        nL = (1.0 + D_LL)*pL*math.exp(min(aL, 20.0)) + D_LP*pP*math.exp(min(aP, 20.0))
        nP = D_PL*pL*math.exp(min(aL, 20.0)) + (1.0 + D_PP)*pP*math.exp(min(aP, 20.0))
        if nL > 5.0 or nP > 5.0: return False
        aL, aP = nL, nP
    return ((1.0 + D_LL)*pL*math.exp(aL) + D_LP*pP*math.exp(aP) <= aL + 1e-12
            and D_PL*pL*math.exp(aL) + (1.0 + D_PP)*pP*math.exp(aP) <= aP + 1e-12)

# Compare OLD p_zeta (standard site-plane RP -> L^3 xy-plaqs -> 2-way Holder -> sqrt(Z_zeta(2*til, |z|^2)))
# vs NEW DIAGONAL-RP p_zeta (diagonal planes x+y=2k, x-y=2k -> ONLY L^3/2 even xy-plaqs! ->
#   asymmetric (p, q) Holder: Z_zlink^{L^3} * [Z_{1p}(p*til, |z|^p)]^{(L^3/2)/p} * [Z_{1p}(q*til)]^{(L^3/2)/q},
#   raised to 2/L^3 -> exp(2*lz_zlink + (1/p)*ln Z_{1p}(p*til, |z|^p) + (1/q)*ln Z_{1p}(q*til) - 6*f_lb)!)
# WAIT A SECOND! CHECK ALSO:
#   Can we reflect |zeta_P| ONLY onto L^3/2 even xy-plaqs AND ALSO check whether diagonal RP works for
#   a MIXED event (even plaqs + bad links)?
#   YES! For ANY bad-plaquette set T, split T = T_even u T_odd (each has <= |T| elements, by Cauchy-Schwarz
#   E[prod_{T_e} |z| * prod_{T_o} |z|] <= E[prod_{T_e} |z|^2]^{1/2} * E[prod_{T_o} |z|^2]^{1/2}!!
#   HOLD EVERYTHING!! CHECK THAT!!
#   WAIT A SECOND!!
#   In the 2-species KP bound, you need E[prod_{P in T} |zeta_P|] for an ARBITRARY subset T of ALL 3*L^3 plaquettes!
#   Step 1: Split T into 6 sublattices (xy-even, xy-odd, xz-even, xz-odd, yz-even, yz-odd)!
#     Wait: if you only do 3-way (xy, xz, yz), we ALREADY know by exact RP across site planes you get
#     p_zeta^{old} = exp(lz_zlink + 0.5*lz_zeta(2*til, |z|^2) - 3*f_lb)!
#   Step 2: What if we split T into 6 sublattices (even/odd in each orientation) by 2-way Cauchy-Schwarz
#     between even and odd? That puts |zeta_P|^2 on T_even (power 2, raised to 1/2!) ->
#     AND THEN Diagonal RP puts |zeta_P|^2 on ALL L^3/2 even xy-plaqs, raised to (1/2)*(2/L^3) = 1/L^3!
#     WAIT A SECOND!! Look at what happens when you put |zeta_P|^2 on ALL L^3/2 even xy-plaqs (raised to 1/L^3)
#     WITH ASYMMETRIC (p, q) HOLDER between even xy (carrying |zeta_P|^2) and odd xy (carrying 1)!!
#       Numerator = Z_zlink^{L^3} * [Z_{1p}(p*til; |z|^{2p})]^{(L^3/2)/p} * [Z_{1p}(q*til)]^{(L^3/2)/q}
#       Raised to 1/L^3:
#         p_zeta^{DIAG-ASYM}(p) = exp(lz_zlink + (1/(2p))*ln Z_{1p}(p*til; |z|^{2p}) + (1/(2q))*ln Z_{1p}(q*til) - 3*f_lb)!!
#     CHECK AT p = 1, q = inf (drop odd xy <= 1!!):
#       p_zeta^{DIAG-ASYM}(p=1) = exp(lz_zlink + 0.5*ln Z_{1p}(1*til; |z|^2) - 3*f_lb)  [NO! At q=inf, (1/q)*ln Z_{1p}(q*til) -> -0!
#       WAIT: CHECK LIMIT q -> inf of (1/q) * ln Z_{1p}(q*til)!!
#       Since Z_{1p}(q*til) = int e^{-2*sum phi_i - q*til} <= Z_1^4, as q -> inf,
#       (1/q) * ln Z_{1p}(q*til) -> 0 (NOT ln Z_1^4)!! Wait: NO! By Holder with p=1, q=inf:
#       int f * g <= (int |f|) * ||g||_inf = Z_{1p}(1*til; |z|^2)^{L^3/2} * 1  !!
#       YES!! Because ||e^{-odd}||_inf = 1!!]
#     NOW CHECK BOTH:
#       (A) Pure Diagonal RP (T subset of even ONLY -> |z|^1 on L^3/2, root 2/L^3 -> C_0^2 * E[|z|]):
#           Wait: in KP, for arbitrary T, can we avoid Cauchy-Schwarz between T_even and T_odd by using
#           Diagonal RP directly on T_even (power 1) * T_odd (power 1)??
#           NO! To separate T_even from T_odd you need either CS (giving |z|^2 and root 1/L^3) OR Holder!
#           WAIT: WITH DIAGONAL RP ON `xy-even` (AFTER CS BETWEEN EVEN & ODD), YOU GET `|z|^2` ON `L^3/2` EVEN PLAQS
#           AND `1` ON `L^3/2` ODD PLAQS -> ASYMMETRIC HOLDER (p, q) WITH `p in (1, 4)` OPTIMIZES `p_zeta` FOR FREE!
#       LET'S TEST BOTH (A) `p_zeta^{DIAG-1pow}` (1-power |z|, root 2/L^3) AND (B) `p_zeta^{DIAG-ASYM}(p)` (2-power |z|^2, root 1/L^3)!

def eval_diag_rp(beta, r_link, d0, n_pw=140):
    pts = sorted(set([0.0, d0, min(math.pi, d0 + 6.0/math.sqrt(max(beta, 1.0))), math.pi]))
    rgs = []; wgs = []
    for a, b in zip(pts[:-1], pts[1:]):
        if b - a < 1e-12: continue
        g, w = np.polynomial.legendre.leggauss(70)
        rgs.append(a + 0.5*(b-a)*(g + 1.0)); wgs.append(0.5*(b-a)*w)
    rg = np.concatenate(rgs); wg = np.concatenate(wgs)
    ph = fc.exact_phi_beta(beta, rg); ph_til = lin_cap_vec(beta, rg, d0)
    ns = np.arange(1, n_pw + 1, dtype=np.float64)
    basis = (2.0 / math.pi) * np.sin(rg)[None, :] * np.sin(ns[:, None] * rg[None, :]) * wg[None, :]
    vl = 2.0 * ph; ml = float(np.min(vl))
    bn = basis @ np.exp(-np.clip(vl - ml, 0., 500.)); b4_n3 = (bn ** 4) / (ns ** 3)
    mask_hi = rg >= d0; r_hi = rg[mask_hi]; w_hi = wg[mask_hi]
    basis_hi = (2.0 / math.pi) * np.sin(r_hi)[None, :] * np.sin(ns[:, None] * r_hi[None, :]) * w_hi[None, :]
    diff_hi = np.maximum(0.0, ph[mask_hi] - ph_til[mask_hi])
    zeta_hi = 1.0 - np.exp(-np.clip(diff_hi, 0., 500.))

    def z1p(mult, zpow=0.0):
        if zpow == 0.0:
            v = mult * ph_til; mv = float(np.min(v))
            an = basis @ np.exp(-np.clip(v - mv, 0., 500.))
        else:
            v = mult * ph_til[mask_hi]; mv = float(np.min(v))
            an = basis_hi @ (np.exp(-np.clip(v - mv, 0., 500.)) * (zeta_hi ** zpow))
        return -(4.0*ml + mv) + math.log(max(1e-300, float(np.sum(an * b4_n3))))

    phi_d0 = fc.exact_phi_beta(beta, d0)
    Lb2, Zbad = fc.radial_l0_Lbad(beta, r_link, mult_plaq=2.0)
    Lb2_til = Lb2 + math.exp(-2.0 * phi_d0) * Zbad
    L0_2p, Zt = fc.radial_l0_Lbad(beta, 0.0, mult_plaq=2.0)
    lz_zlink = math.log(max(L0_2p + math.exp(-2.0 * phi_d0) * Zt, 1e-300))
    f_lb = exact_f_lb_172c(beta)

    pL_old = math.exp(math.log(max(Lb2_til, 1e-300)) + 0.5*z1p(2.0, 0.0) - 3.0*f_lb)
    pZ_old = math.exp(lz_zlink + 0.5*z1p(2.0, 2.0) - 3.0*f_lb)

    # (A) Diagonal RP 1-power |z| (root 2/L^3), optimized over asymmetric Holder p >= 1!
    best_A = 1e9; best_pA = 1.0
    for p in [1.0, 1.05, 1.15, 1.25, 1.4, 1.6, 2.0, 2.5, 3.0, 4.0]:
        if p == 1.0:
            val = math.exp(2.0*lz_zlink + z1p(1.0, 1.0) - 6.0*f_lb)
        else:
            q = p / (p - 1.0)
            val = math.exp(2.0*lz_zlink + (1.0/p)*z1p(p, p) + (1.0/q)*z1p(q, 0.0) - 6.0*f_lb)
        if val < best_A: best_A = val; best_pA = p

    # (B) Diagonal RP 2-power |z|^2 (after even/odd CS, root 1/L^3!), optimized over asymmetric Holder p >= 1!
    best_B = 1e9; best_pB = 2.0
    for p in [1.0, 1.1, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 5.0]:
        if p == 1.0:
            val = math.exp(lz_zlink + 0.5*z1p(1.0, 2.0) - 3.0*f_lb)
        else:
            q = p / (p - 1.0)
            val = math.exp(lz_zlink + (0.5/p)*z1p(p, 2.0*p) + (0.5/q)*z1p(q, 0.0) - 3.0*f_lb)
        if val < best_B: best_B = val; best_pB = p

    return pL_old, pZ_old, best_A, best_pA, best_B, best_pB

print("  (rl=0.520, d0=0.450, FCRT-172c):", flush=True)
for bv in [10.08, 9.0, 8.0, 7.0, 6.0, 5.40]:
    pL, pZo, pZA, pA, pZB, pB = eval_diag_rp(bv, 0.520, 0.450)
    print("  b=%5.2f | pL=%.4f | pZ_old=%.4f | DIAG-1pow(p=%.2f)=%.4f (%.2fx) | DIAG-2pow(p=%.2f)=%.4f (%.2fx) | D4(B)=%s" % (
        bv, pL, pZo, pA, pZA, pZo/pZA, pB, pZB, pZo/pZB,
        "PASS!!" if kp_2sp(pL, pZB, 3,4,4,4) else "no"), flush=True)

print("DONE in %.1fs" % (time.time() - t0), flush=True)
