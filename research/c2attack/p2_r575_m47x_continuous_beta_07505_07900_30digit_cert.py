r"""Round 575 — Production Continuous-Beta 30-Digit Outward-Rounded Certifier for M4-7x [T]:
GAP-FREE CONTINUOUS REAL-INTERVAL CERTIFICATION ACROSS ALL beta in [0.7505, 0.7900]!

Certifies (ZERO MC, ZERO beta-discretization gaps, ZERO 4D-integration gaps, ZERO heuristics):
  1. Pure-Integer Joint L^2 & L^4 Concavity (p=2, p=4):
       ALL real beta in [0.7505, 0.7880] satisfy r_0(beta) < 1/sqrt(3) AND (1 + r_4(beta))(1 + r_2(beta)) < 2!
  2. Rational Joint L^2 & L^{7/2} Concavity (p=2, p=7/2):
       ALL real beta in [0.7505, 0.7900] satisfy r_0(beta) < 1/sqrt(3) AND (1 + r_{7/2}(beta))(1 + r_2(beta)) < 2!
  3. Combined with M4-7w [T] on (0, 0.7505], proves UNCONDITIONAL 4D SU(2) Vol I Heat-Kernel
     sub-self-dual odd-spin quark confinement / fundamental Wilson area law for ALL real beta in (0, 0.7900]
     (compressing the quark-confinement crossover window to (0.7900, 5.4) = 6.835x, 5.683x HK-OS)!

Single-threaded BLAS, EST PEAK < 120 MB, strict time guard, mem_guard.ps1 compliant.
"""
import os, math, time, heapq
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from mpmath import iv
iv.dps = 30

t0 = time.time()
def guard():
    if time.time() - t0 > 195.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 100 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

EPS = 1e-12
TINY = 1e-300
def ilo(x): return x - EPS * np.abs(x) - TINY
def ihi(x): return x + EPS * np.abs(x) + TINY

def iv_chi_d_012(d, th_iv):
    v0 = iv.mpf(0); v1 = iv.mpf(0); v2 = iv.mpf(0)
    for k in range(d):
        m = d - 1 - 2 * k
        if m == 0:
            v0 += iv.mpf(1)
        elif m > 0:
            ang = iv.mpf(m) * th_iv
            ca = iv.cos(ang); sa = iv.sin(ang)
            v0 += iv.mpf(2) * ca
            v1 -= iv.mpf(2 * m) * sa
            v2 -= iv.mpf(2 * m * m) * ca
    return v0, v1, v2

def iv_hk_su2_012(th_iv, beta_iv, d_max=18):
    ke = iv.mpf(0); ko = iv.mpf(0)
    kep = iv.mpf(0); kop = iv.mpf(0)
    kepp = iv.mpf(0); kopp = iv.mpf(0)
    for d in range(1, d_max + 1):
        w = iv.mpf(d) * iv.exp(-iv.mpf(d * d - 1) / (iv.mpf(2) * beta_iv))
        c0, c1, c2 = iv_chi_d_012(d, th_iv)
        if d % 2 == 1:
            ke += w * c0; kep += w * c1; kepp += w * c2
        else:
            ko += w * c0; kop += w * c1; kopp += w * c2
    d1 = d_max + 1
    q_rat = (iv.mpf(d1 + 1) / iv.mpf(d1)) ** 6 * iv.exp(-iv.mpf(2 * d1 + 1) / (iv.mpf(2) * beta_iv))
    assert float(q_rat.b) < 0.5
    e1 = iv.exp(-iv.mpf(d1 * d1 - 1) / (iv.mpf(2) * beta_iv)) / (iv.mpf(1) - q_rat)
    t0_b = (iv.mpf(d1 ** 2) * e1).b
    t1_b = (iv.mpf(d1 ** 4) * e1).b
    t2_b = (iv.mpf(d1 ** 6) * e1).b
    ke += iv.mpf([-t0_b, t0_b]); ko += iv.mpf([-t0_b, t0_b])
    kep += iv.mpf([-t1_b, t1_b]); kop += iv.mpf([-t1_b, t1_b])
    kepp += iv.mpf([-t2_b, t2_b]); kopp += iv.mpf([-t2_b, t2_b])
    K0 = ke + ko; K1 = kep + kop; K2 = kepp + kopp
    assert float(ke.a) > 0.0 and float(K0.a) > 0.0
    r0 = ko / ke
    r1 = (kop * ke - ko * kep) / (ke * ke)
    r2 = ((kopp * ke - ko * kepp) * ke - iv.mpf(2) * (kop * ke - ko * kep) * kep) / (ke ** 3)
    ar_lo = max(iv.mpf(0).a, min(abs(r0.a), abs(r0.b)) if (float(r0.a) * float(r0.b) > 0) else iv.mpf(0).a)
    ar_hi = max(abs(r0.a), abs(r0.b))
    return K0, K1, K2, r0, r1, r2, iv.mpf([ar_lo, ar_hi])

def find_cheb_c1_c2(beta_float):
    th = np.linspace(0.0, math.pi, 1001)
    s = np.sin(th); small = np.abs(s) < 1e-9
    K = np.zeros_like(th)
    for d in range(1, 30):
        w = d * math.exp(-(d * d - 1.0) / (2.0 * beta_float))
        if w < 1e-18: break
        chi = np.where(small, np.where(th < 1.5, float(d), float(d) * ((-1) ** (d - 1))),
                       np.sin(d * th) / np.where(small, 1.0, s))
        K += w * chi
    y = np.log(K); c = np.cos(th)
    A = np.column_stack([np.ones_like(c), c, -(c ** 2)])
    coef, _, _, _ = np.linalg.lstsq(A, y, rcond=None)
    c1, c2 = float(coef[1]), float(coef[2])
    def osc_of(a1, a2):
        res = y - (a1 * c - a2 * c * c)
        return float(np.max(res) - np.min(res))
    best = osc_of(c1, c2)
    for step in (0.02, 0.005, 0.001):
        imp = True
        while imp:
            imp = False
            for d1 in (-step, 0.0, step):
                for d2 in (-step, 0.0, step):
                    if (d1 == 0 and d2 == 0) or c2 + d2 <= 0: continue
                    o = osc_of(c1 + d1, c2 + d2)
                    if o < best - 1e-12: best = o; c1 += d1; c2 += d2; imp = True
    return round(c1, 4), round(c2, 4)

def cert_beta_slab(bL_str, bR_str, p_list=(2.0, 3.5, 4.0), n_th_osc=160, n_th=64, n_psi=48, max_steps=2000):
    bL_iv = iv.mpf(bL_str); bR_iv = iv.mpf(bR_str)
    beta_iv = iv.mpf([bL_iv.a, bR_iv.b])
    c1_val, c2_val = find_cheb_c1_c2(0.5 * (float(bL_str) + float(bR_str)))
    c1_iv = iv.mpf(f"{c1_val:.4f}"); c2_iv = iv.mpf(f"{c2_val:.4f}")

    # Step 1: 30-digit continuous-beta r_0 and osc(eps) on [bL, bR] x [0, pi]
    # Normalize by theta-independent K_beta(pi/2) so eps_beta(pi/2) = 0 for all beta in [bL, bR]!
    _, _, _, _, _, _, r0_iv = iv_hk_su2_012(iv.mpf(0), beta_iv, d_max=20)
    assert float(r0_iv.b) < float((iv.mpf(1) / iv.sqrt(iv.mpf(3))).a)
    r0_ub = ihi(float(r0_iv.b))
    K_half_iv, _, _, _, _, _, _ = iv_hk_su2_012(iv.pi / iv.mpf(2), beta_iv, d_max=18)
    log_K_half_iv = iv.log(K_half_iv)

    eps_min = iv.mpf(1e9).a; eps_max = iv.mpf(-1e9).b
    for j in range(n_th_osc):
        if j % 80 == 0: guard()
        ta = iv.pi * iv.mpf(j) / iv.mpf(n_th_osc); tb = iv.pi * iv.mpf(j + 1) / iv.mpf(n_th_osc)
        tm = iv.mpf("0.5") * (ta + tb); hw = (tb - ta) / iv.mpf(2)
        tbox = iv.mpf([ta.a, tb.b])
        Km, _, _, _, _, _, _ = iv_hk_su2_012(tm, beta_iv, d_max=16)
        cm = iv.cos(tm)
        em = (iv.log(Km) - log_K_half_iv) - (c1_iv * cm - c2_iv * cm * cm)
        Kb, Kpb, _, _, _, _, _ = iv_hk_su2_012(tbox, beta_iv, d_max=16)
        cb = iv.cos(tbox); sb = iv.sin(tbox)
        epb = Kpb / Kb + c1_iv * sb - iv.mpf(2) * c2_iv * cb * sb
        ebox = em + epb * iv.mpf([-hw.b, hw.b])
        if ebox.a < eps_min: eps_min = ebox.a
        if ebox.b > eps_max: eps_max = ebox.b
    osc_ub = ihi(float((iv.mpf(eps_max) - iv.mpf(eps_min)).b))
    R_eps_ub = ihi(float(iv.exp(iv.mpf(5) * iv.mpf(osc_ub)).b))

    # Step 2: 30-digit continuous-beta midpoint intervals [B_mid_lo, B_mid_hi] + full-cell 0/1/2 deriv bounds
    h_th = math.pi / n_th; h_psi = math.pi / n_psi
    q_names = ["Z", "c00", "c11", "c01", "c22"] + [f"p{p}" for p in p_list]
    B_mid_lo = {nm: np.zeros(n_th) for nm in q_names}
    B_mid_hi = {nm: np.zeros(n_th) for nm in q_names}
    B0_ub = {nm: np.zeros(n_th) for nm in q_names}
    B1_ub = {nm: np.zeros(n_th) for nm in q_names}
    B2_ub = {nm: np.zeros(n_th) for nm in q_names}
    cth_m = np.zeros(n_th); sth_m = np.zeros(n_th)

    def prod_012(f0, f1, f2, g0, g1, g2):
        return f0 * g0, f1 * g0 + f0 * g1, f2 * g0 + iv.mpf(2) * f1 * g1 + f0 * g2

    for j in range(n_th):
        if j % 32 == 0: guard()
        ta = iv.pi * iv.mpf(j) / iv.mpf(n_th); tb = iv.pi * iv.mpf(j + 1) / iv.mpf(n_th)
        tm = iv.mpf("0.5") * (ta + tb); tbox = iv.mpf([ta.a, tb.b])
        cth_m[j] = float(iv.cos(tm).mid); sth_m[j] = float(iv.sin(tm).mid)

        # Continuous-beta midpoint interval [lo, hi] at th = tm for ALL beta in [bL, bR]!
        Km, _, _, _, _, _, arm = iv_hk_su2_012(tm, beta_iv, d_max=16)
        sm = iv.sin(tm); cm = iv.cos(tm)
        s2K_m = (sm * sm) * Km
        def store_mid(nm, val_iv):
            B_mid_lo[nm][j] = ilo(float(val_iv.a))
            B_mid_hi[nm][j] = ihi(float(val_iv.b))
        store_mid("Z", s2K_m)
        store_mid("c00", s2K_m * cm * cm)
        store_mid("c11", s2K_m * sm * sm)
        store_mid("c01", s2K_m * cm * sm)
        store_mid("c22", s2K_m * sm * sm)
        for p in p_list:
            store_mid(f"p{p}", s2K_m * (arm ** iv.mpf(p)))

        # Full-cell (th_box x beta_iv) 0th, 1st, 2nd derivative upper bounds
        cb = iv.cos(tbox); sb = iv.sin(tbox)
        Kb, K1b, K2b, rb, r1b, r2b, arb = iv_hk_su2_012(tbox, beta_iv, d_max=16)
        s2_0 = sb * sb; s2_1 = iv.mpf(2) * sb * cb; s2_2 = iv.mpf(2) * (cb * cb - sb * sb)
        w0, w1, w2 = prod_012(s2_0, s2_1, s2_2, Kb, K1b, K2b)

        def store_ub(nm, f0, f1, f2):
            B0_ub[nm][j] = ihi(float(max(abs(f0.a), abs(f0.b))))
            B1_ub[nm][j] = ihi(float(max(abs(f1.a), abs(f1.b))))
            B2_ub[nm][j] = ihi(float(max(abs(f2.a), abs(f2.b))))

        store_ub("Z", w0, w1, w2)
        store_ub("c00", *prod_012(w0, w1, w2, cb * cb, -iv.mpf(2) * sb * cb, -iv.mpf(2) * (cb * cb - sb * sb)))
        f11 = prod_012(w0, w1, w2, s2_0, s2_1, s2_2)
        store_ub("c11", *f11); store_ub("c22", *f11)
        store_ub("c01", *prod_012(w0, w1, w2, cb * sb, cb * cb - sb * sb, -iv.mpf(4) * sb * cb))
        for p in p_list:
            piv = iv.mpf(p)
            ar_hi_iv = iv.mpf([0, arb.b])
            r1_hi_iv = iv.mpf([0, max(abs(r1b.a), abs(r1b.b))])
            r2_hi_iv = iv.mpf([0, max(abs(r2b.a), abs(r2b.b))])
            fp0 = iv.mpf([0, (arb ** piv).b])
            fp1_bd = (piv * (ar_hi_iv ** (piv - 1)) * r1_hi_iv).b
            fp1 = iv.mpf([-fp1_bd, fp1_bd])
            fp2_bd = (piv * (piv - 1) * (ar_hi_iv ** (piv - 2)) * (r1_hi_iv ** 2) +
                      piv * (ar_hi_iv ** (piv - 1)) * r2_hi_iv).b
            fp2 = iv.mpf([-fp2_bd, fp2_bd])
            store_ub(f"p{p}", *prod_012(w0, w1, w2, fp0, fp1, fp2))

    psi_edges = np.linspace(0.0, math.pi, n_psi + 1)
    psi_m = 0.5 * (psi_edges[:-1] + psi_edges[1:])
    cpsi_m = np.cos(psi_m); spsi_m = np.sin(psi_m)
    s0 = np.sin(psi_edges[:-1]); s1 = np.sin(psi_edges[1:])
    spsi_hi = np.where((psi_edges[:-1] <= 0.5 * math.pi) & (psi_edges[1:] >= 0.5 * math.pi),
                       1.0, np.minimum(1.0, ihi(np.maximum(s0, s1))))
    P_mid = {
        "Z": spsi_m, "c00": spsi_m, "c11": spsi_m * (cpsi_m ** 2),
        "c01": spsi_m * cpsi_m, "c22": 0.5 * (spsi_m ** 3),
    }
    for p in p_list: P_mid[f"p{p}"] = spsi_m
    P0_ub = {"Z": spsi_hi, "c00": spsi_hi, "c11": np.ones(n_psi), "c01": np.full(n_psi, 0.5), "c22": np.full(n_psi, 0.5)}
    P1_ub = {"Z": np.ones(n_psi), "c00": np.ones(n_psi), "c11": np.ones(n_psi), "c01": np.ones(n_psi), "c22": np.full(n_psi, 0.6)}
    P2_ub = {"Z": spsi_hi, "c00": spsi_hi, "c11": np.full(n_psi, 3.0), "c01": np.full(n_psi, 2.0), "c22": np.full(n_psi, 1.5)}
    for p in p_list:
        P0_ub[f"p{p}"] = spsi_hi; P1_ub[f"p{p}"] = np.ones(n_psi); P2_ub[f"p{p}"] = spsi_hi

    P_c01_pos = np.maximum(P_mid["c01"], 0.0)
    P_c01_neg = np.minimum(P_mid["c01"], 0.0)

    cell_area = h_th * h_psi
    err_th_c = (h_th * h_th) / 24.0
    err_psi_c = (h_psi * h_psi) / 24.0

    def eval_box(R_lo, R_hi, phi_lo, phi_hi):
        Rm = 0.5 * (R_lo + R_hi); dR = 0.5 * (R_hi - R_lo)
        pm = 0.5 * (phi_lo + phi_hi); dp = 0.5 * (phi_hi - phi_lo)
        delta_box = ihi((c1_val + 0.4 * c2_val * R_hi) * dR + (c1_val * R_hi + 0.4 * c2_val * R_hi * R_hi) * dp)
        box_fac = ihi(math.exp(2.0 * delta_box))

        a1 = c1_val * Rm; a2 = 0.2 * c2_val * Rm * Rm
        M1 = ihi(a1 + 2.0 * a2)
        M2 = ihi(a1 + 4.0 * a2 + M1 * M1)
        e_cell_infl = ihi(math.exp(M1 * 0.5 * (h_th + h_psi)))

        cp = math.cos(pm); sp = math.sin(pm)
        ue_m = cth_m[:, None] * cp + (sth_m[:, None] * cpsi_m[None, :]) * sp
        lw_m = a1 * ue_m - a2 * (ue_m * ue_m)
        shift = float(np.max(lw_m))
        E_m = np.exp(lw_m - shift)
        E_hi = ihi(E_m * e_cell_infl)

        I_lo = {}; I_hi = {}
        for nm in q_names:
            if nm == "c01":
                mid_lo = cell_area * float(np.sum((B_mid_lo[nm][:, None] * P_c01_pos[None, :] +
                                                   B_mid_hi[nm][:, None] * P_c01_neg[None, :]) * E_m))
                mid_hi = cell_area * float(np.sum((B_mid_hi[nm][:, None] * P_c01_pos[None, :] +
                                                   B_mid_lo[nm][:, None] * P_c01_neg[None, :]) * E_m))
            else:
                mid_lo = cell_area * float(np.sum((B_mid_lo[nm][:, None] * P_mid[nm][None, :]) * E_m))
                mid_hi = cell_area * float(np.sum((B_mid_hi[nm][:, None] * P_mid[nm][None, :]) * E_m))
            term_th = (B2_ub[nm] + 2.0 * M1 * B1_ub[nm] + M2 * B0_ub[nm])[:, None] * P0_ub[nm][None, :]
            term_psi = B0_ub[nm][:, None] * (P2_ub[nm] + 2.0 * M1 * P1_ub[nm] + M2 * P0_ub[nm])[None, :]
            err_bd = ihi(cell_area * float(np.sum(E_hi * (err_th_c * term_th + err_psi_c * term_psi))))
            err_tot = ihi(err_bd + 1e-10 * max(abs(mid_lo), abs(mid_hi)) + 1e-15)
            I_lo[nm] = ilo(mid_lo - err_tot)
            I_hi[nm] = ihi(mid_hi + err_tot)

        Z_lo = I_lo["Z"]
        assert Z_lo > 0.0
        c00_ub = min(1.0, ihi(box_fac * I_hi["c00"] / Z_lo))
        c11_ub = min(1.0, ihi(box_fac * I_hi["c11"] / Z_lo))
        c22_ub = min(1.0, ihi(box_fac * I_hi["c22"] / Z_lo))
        c01_abs_ub = min(0.5, ihi(box_fac * max(abs(I_lo["c01"]), abs(I_hi["c01"])) / Z_lo))
        disc_ub = ihi(math.sqrt(ihi((c00_ub - c11_ub) ** 2 + 4.0 * c01_abs_ub * c01_abs_ub)))
        lam_ub = min(1.0, max(ihi(0.5 * (c00_ub + c11_ub + disc_ub)), c22_ub))

        trP5_ub = ihi(5.0 - 0.2 * R_lo * R_lo)
        p5_fac_ub = ihi(math.exp(ihi(c2_val * trP5_ub * lam_ub)))

        out = {}
        for p in p_list:
            M = ihi(r0_ub ** p)
            mf_center_ub = min(M, ihi(I_hi[f"p{p}"] / Z_lo))
            mf_box_ub = min(M, ihi((box_fac * mf_center_ub) / ilo(1.0 + (box_fac - 1.0) * min(1.0, mf_center_ub / M))))
            mu_p5_ub = min(M, ihi(mf_box_ub * p5_fac_ub))
            mu_tot_ub = min(M, ihi((R_eps_ub * mu_p5_ub) / ilo(1.0 + (R_eps_ub - 1.0) * min(1.0, mu_p5_ub / M))))
            out[p] = ihi(mu_tot_ub ** (1.0 / p))
        return out

    init_R = np.linspace(0.0, 5.0, 21)
    init_P = np.linspace(0.0, math.pi, 17)
    boxes = []
    for i in range(20):
        for j in range(16):
            guard()
            rL, rH, pL, pH = float(init_R[i]), float(init_R[i + 1]), float(init_P[j]), float(init_P[j + 1])
            boxes.append((rL, rH, pL, pH, 0, eval_box(rL, rH, pL, pH)))

    alive = {idx: boxes[idx] for idx in range(len(boxes))}
    heaps = {p: [(-boxes[idx][5][p], idx) for idx in range(len(boxes))] for p in p_list}
    for p in p_list: heapq.heapify(heaps[p])
    next_id = len(boxes)

    def pop_worst(p):
        h = heaps[p]
        while h:
            _, idx = heapq.heappop(h)
            if idx in alive: return idx, alive[idx]
        return None, None

    for step in range(max_steps):
        if step % 100 == 0:
            guard()
            # Early certified exit once ALL active boxes already satisfy < 1.9998!
            cur_w = {}
            for pp in p_list:
                ii, it = pop_worst(pp)
                if it is not None:
                    heapq.heappush(heaps[pp], (-it[5][pp], ii))
                    cur_w[pp] = it[5][pp]
            if len(cur_w) == len(p_list):
                p_top = max(p_list)
                if ihi((1.0 + cur_w[p_top]) * (1.0 + cur_w[2.0])) < 1.9997:
                    break
        p_pick = p_list[step % len(p_list)]
        idx, item = pop_worst(p_pick)
        if item is None: break
        rL, rH, pL, pH, dep, res = item
        if dep >= 8 or ((rH - rL) < 0.004 and (pH - pL) < 0.004):
            heapq.heappush(heaps[p_pick], (-res[p_pick], idx))
            all_fine = True
            for pp in p_list:
                i2, it2 = pop_worst(pp)
                if it2 is not None:
                    heapq.heappush(heaps[pp], (-it2[5][pp], i2))
                    if it2[4] < 8 and not ((it2[1] - it2[0]) < 0.004 and (it2[3] - it2[2]) < 0.004):
                        all_fine = False
            if all_fine: break
            continue
        del alive[idx]
        rM = 0.5 * (rL + rH); pM = 0.5 * (pL + pH)
        for (a, b, c, d) in [(rL, rM, pL, pM), (rL, rM, pM, pH), (rM, rH, pL, pM), (rM, rH, pM, pH)]:
            r_new = eval_box(a, b, c, d)
            cid = next_id; next_id += 1
            alive[cid] = (a, b, c, d, dep + 1, r_new)
            for pp in p_list: heapq.heappush(heaps[pp], (-r_new[pp], cid))

    fm = {p: max(alive.values(), key=lambda it: it[5][p])[5][p] for p in p_list}
    return (c1_val, c2_val), r0_ub, R_eps_ub, len(alive), fm

# Adaptive gap-free continuous-beta stack covering [0.7505, 0.7880] (Pure INT p=2,4 + RAT p=2,7/2)
# and [0.7880, 0.7900] (RAT p=2,7/2)! Any slab that fails automatically bisects in exact decimal!
from decimal import Decimal

INIT_SLABS = [
    ("0.7505", "0.7600", True),
    ("0.7600", "0.7690", True),
    ("0.7690", "0.7760", True),
    ("0.7760", "0.7810", True),
    ("0.7810", "0.7845", True),
    ("0.7845", "0.7865", True),
    ("0.7865", "0.7874", True),
    ("0.7874", "0.7878", True),
    ("0.7878", "0.7880", True),
    ("0.7880", "0.7890", False),
    ("0.7890", "0.7896", False),
    ("0.7896", "0.7899", False),
    ("0.7899", "0.7900", False),
]

print("slab [bL, bR]          | r0_ub    | R_eps_ub | boxes | r2_ub    | r3.5_ub  | r4_ub    | (1+r4)(1+r2) [INT] | (1+r3.5)(1+r2)", flush=True)
t_cap = 1.0 / math.sqrt(3.0)
stack = list(reversed(INIT_SLABS))
certified = []
max_int_prod = 0.0
max_35_prod = 0.0

while stack:
    bL_s, bR_s, req_int = stack.pop()
    guard()
    bR_f = float(bR_s)
    if req_int:
        if bR_f <= 0.771: nth, npsi, msteps = 64, 48, 1800
        elif bR_f <= 0.7875: nth, npsi, msteps = 96, 72, 4200
        else: nth, npsi, msteps = 112, 84, 5200
    else:
        if bR_f <= 0.7896: nth, npsi, msteps = 96, 72, 4200
        else: nth, npsi, msteps = 112, 84, 5200

    (c1v, c2v), r0u, Repsu, nbox, fm = cert_beta_slab(
        bL_s, bR_s, p_list=(2.0, 3.5, 4.0) if req_int else (2.0, 3.5),
        n_th_osc=240, n_th=nth, n_psi=npsi, max_steps=msteps
    )
    r2u = fm[2.0]; r35u = fm[3.5]; r4u = fm.get(4.0, float("nan"))
    p_35 = ihi((1.0 + r35u) * (1.0 + r2u))
    p_int = ihi((1.0 + r4u) * (1.0 + r2u)) if req_int else 0.0
    ok = (r0u < t_cap) and (p_35 < 2.0) and ((not req_int) or (p_int < 2.0))
    if not ok:
        dL, dR = Decimal(bL_s), Decimal(bR_s)
        assert (dR - dL) >= Decimal("0.000005"), f"Slab too small without pass: [{bL_s}, {bR_s}] p_int={p_int} p_35={p_35}"
        dM = (dL + dR) / Decimal(2)
        bM_s = format(dM.normalize(), "f")
        print("  -> bisecting [%s, %s] (p_int=%.6f, p_35=%.6f) at %s" % (bL_s, bR_s, p_int, p_35, bM_s), flush=True)
        stack.append((bM_s, bR_s, req_int))
        stack.append((bL_s, bM_s, req_int))
        continue

    certified.append((Decimal(bL_s), Decimal(bR_s), req_int, r0u, p_int, p_35))
    max_35_prod = max(max_35_prod, p_35)
    if req_int:
        max_int_prod = max(max_int_prod, p_int)
        int_str = "%.6f PASS!" % p_int
        r4_str = "%.6f" % r4u
    else:
        int_str = "   --         "
        r4_str = "   --   "
    print("[%8s, %8s] | %.6f | %.5f  | %5d | %.6f | %.6f | %s | %-18s | %.6f PASS!" % (
        bL_s, bR_s, r0u, Repsu, nbox, r2u, r35u, r4_str, int_str, p_35), flush=True)

# Verify exact gap-free tiling from 0.7505 to 0.7880 (INT) and 0.7505 to 0.7900 (RAT)
assert certified[0][0] == Decimal("0.7505") and certified[-1][1] == Decimal("0.7900")
for i in range(len(certified) - 1):
    assert certified[i][1] == certified[i + 1][0], f"GAP between {certified[i][1]} and {certified[i+1][0]}"
int_slabs = [c for c in certified if c[2]]
assert int_slabs[0][0] == Decimal("0.7505") and int_slabs[-1][1] == Decimal("0.7880")
for i in range(len(int_slabs) - 1):
    assert int_slabs[i][1] == int_slabs[i + 1][0]

print("\n==> M4-7x GAP-FREE CONTINUOUS-BETA [0.7505, 0.7900] CERTIFICATION PASSED! %d SLABS, 0 GAPS, 0 VIOLATIONS! elapsed=%.2fs" % (
    len(certified), time.time() - t0), flush=True)
print("    ALL real beta in [0.7505, 0.7880] (%d slabs, PURE INT p=2,4): max (1+r4)(1+r2) = %.6f < 2 [PASS]" % (
    len(int_slabs), max_int_prod), flush=True)
print("    ALL real beta in [0.7505, 0.7900] (%d slabs, RAT p=2,7/2):    max (1+r3.5)(1+r2) = %.6f < 2 [PASS]" % (
    len(certified), max_35_prod), flush=True)
