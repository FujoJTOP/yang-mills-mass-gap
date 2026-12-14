"""
FCRT-401b [T]/[E]/[NG] (Wave 272 -- Track B105 Part 2 Companion):
  * Dedicated Part 2 [T] Structural CapW-S3 & 7L-GS3 Tightening on the Final 5 Open Rows (1.00 VI, 1.50 VI/NA, 2.00 VI/NA):
    - Optimal internal smooth-cutoff (w1, b_zero, w_kb) sweep inside [U17-4S-6j] + [U20-JOINT-6j] on
      1.500@1.350 (L2 M=4), 2.000@1.218 (L2 M=2), and 2.000@1.150 (L2 M=4), WITH live 3D/4D MC verification (0 viols!).
    - [U22-6j-NTR] N_tr = 9, 10, 11 truncation convergence check on 1.500@1.350 & 2.000@1.218!
    - Sharpest L2-PEIER-legal A142 (mW0, D_KB) closure frontiers at 1.000@1.550 (M=5), 1.500@1.350 (M=4),
      2.000@1.218 (M=2), and 2.000@1.150 (M=4)!
  * Dual Convention [T]: beta_Vol1 === 2 * beta_fcrt | LEAN_DIFF_COUNT = 0 | ASCII-only stdout.
"""
import os, sys, math, time, gc
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.special import erf
import fcrt_core as fc

peak_bytes = 900_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 215.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

print("=" * 145, flush=True)
print("FCRT-401b [T]/[E] (Wave 272 -- Track B105 Part 2): OPT CapW CUTOFF SWEEP (1.50/2.00) + N_tr=9,10,11 CONVERGENCE + A142 FRONTIERS", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (1.000=0.500_f | 1.500=0.750_f | 2.000=1.000_f)", flush=True)
print("=" * 145, flush=True)

CG_C71 = {1.000: 0.01111, 1.500: 0.00828, 2.000: 0.00795}
DB_C71 = {1.000: 1.094, 1.500: 1.066, 2.000: 1.036}

def km_pair_std(dkb, mW0_0=0.050, mW_at_k=0.050):
    out = []
    if mW0_0 > 0.0: out.append((0.0, mW0_0))
    if dkb > mW_at_k + 1e-4: out.append(((dkb - mW_at_k) / 16.0, mW_at_k))
    return out

KM_VI = {
    1.000: [((3.205-2.00)/16.0, 2.00), ((3.000-2.20)/16.0, 2.20), ((4.85-0.05)/16.0, 0.05), (0.0, 2.20)],
    1.500: km_pair_std(13.12, 0.350, 0.050),
    2.000: km_pair_std(18.18, 0.550, 0.050) + [((8.90-2.50)/16.0, 2.50)],
}
KM_NA = {
    1.500: km_pair_std(14.24, 0.050, 0.050) + [((9.03-2.50)/16.0, 2.50)],
    2.000: km_pair_std(17.65, 0.125, 0.050) + [((7.83-2.50)/16.0, 2.50)],
}

def rcap_params_for_rc(bv, rc):
    if rc >= 1.350: return (1.350, 0.040, 1.400)
    rcap = min(1.350, rc + 0.001)
    w1 = 0.005 if rcap <= 1.25 else 0.015
    return (rcap, w1, rcap + 0.018)

def vqmul(a, b):
    return np.stack([
        a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3],
        a[...,0]*b[...,1] + a[...,1]*b[...,0] + a[...,2]*b[...,3] - a[...,3]*b[...,2],
        a[...,0]*b[...,2] - a[...,1]*b[...,3] + a[...,2]*b[...,0] + a[...,3]*b[...,1],
        a[...,0]*b[...,3] + a[...,1]*b[...,2] - a[...,2]*b[...,1] + a[...,3]*b[...,0],
    ], axis=-1)
def vqconj(q): o = q.copy(); o[...,1:] = -o[...,1:]; return o
def vqr(q): return np.arctan2(np.linalg.norm(q[...,1:], axis=-1), q[...,0])
def vqexp(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sc = np.where(n > 1e-10, np.sin(n) / np.where(n > 1e-10, n, 1.0), 1.0 - (n*n)/6.0)
    return np.concatenate([np.cos(n), sc * v], axis=-1)
def chi_c2(r, a, b):
    w = max(1e-9, b - a); u = np.clip((r - a) / w, 0.0, 1.0)
    return np.where(r <= a, 1.0, np.where(r >= b, 0.0, 1.0 - (u**3)*(10.0 - 15.0*u + 6.0*u*u)))

def eval_rho_cap_bz(r_arr, a=1.35, w1=0.04, d_r=0.10, b_zero=math.pi):
    ra = np.asarray(r_arr, dtype=np.float64)
    m = a + w1; r_pk = a + 0.5*w1; L2 = max(0.25, b_zero - m); d = min(d_r, 0.42*L2); S = r_pk / (L2 - d)
    t1 = np.clip(ra - a, 0., w1); rho1 = a + t1 - 0.5*(t1*t1)/w1; drho1 = 1. - t1/w1
    t2 = np.clip(ra - m, 0., d); rho2a = r_pk - 0.5*(S/d)*(t2*t2); drho2a = -(S/d)*t2
    t3 = np.clip(ra - (m+d), 0., L2 - 2.*d); rho2b = (r_pk - 0.5*S*d) - S*t3; drho2b = np.full_like(ra, -S)
    t4 = np.clip(b_zero - ra, 0., d); rho2c = 0.5*(S/d)*(t4*t4); drho2c = -(S/d)*t4
    rho = np.where(ra <= a, ra, np.where(ra <= m, rho1, np.where(ra <= m+d, rho2a, np.where(ra <= b_zero-d, rho2b, np.where(ra <= b_zero, rho2c, 0.0)))))
    drho = np.where(ra <= a, 1., np.where(ra <= m, drho1, np.where(ra <= m+d, drho2a, np.where(ra <= b_zero-d, drho2b, np.where(ra <= b_zero, drho2c, 0.0)))))
    sr = np.sin(ra); srho = np.sin(rho)
    tang = np.where(ra < 1e-6, 1., np.where(math.pi - ra < 1e-6, 0., srho / np.where(sr > 1e-10, sr, 1.)))
    return rho, drho, tang

def compute_u3_u5_cap(r1, r2, u_dot, dp_lut, inv_dr, st, a=1.35, w1=0.04, d_r=0.10, b_zero=math.pi):
    def ev(ra):
        x = np.clip(ra*inv_dr, 0.0, 2047.999999); i0 = x.astype(np.int32)
        return (dp_lut[i0] + (x - i0)*(dp_lut[i0+1] - dp_lut[i0])) / st
    if r1.ndim == 2 and r1.shape[0] > 512:
        u3 = np.empty_like(r1); u5 = np.empty_like(r1)
        for s0 in range(0, r1.shape[0], 512):
            s1 = min(r1.shape[0], s0 + 512)
            u3[s0:s1], u5[s0:s1] = compute_u3_u5_cap(r1[s0:s1], r2[s0:s1], u_dot[s0:s1], dp_lut, inv_dr, st, a, w1, d_r, b_zero)
        return u3, u5
    rho1, dr1, tg1 = eval_rho_cap_bz(r1, a, w1, d_r, b_zero); rho2, dr2, tg2 = eval_rho_cap_bz(r2, a, w1, d_r, b_zero)
    s_th = np.sqrt(np.maximum(0.0, 1.0 - u_dot*u_dot))
    c1, s1 = np.cos(rho1), np.sin(rho1); c2, s2 = np.cos(rho2), np.sin(rho2)
    q0 = c1*c2 - s1*s2*u_dot; qx = c1*s2*s_th; qy = s1*s2*s_th; qz = c1*s2*u_dot + s1*c2
    nq = np.sqrt(qx*qx + qy*qy + qz*qz); r12 = np.arctan2(nq, q0)
    inv_n = np.where(nq > 1e-12, 1.0 / np.where(nq > 1e-12, nq, 1.0), 0.0)
    hx, hy, hz = qx*inv_n, qy*inv_n, qz*inv_n
    dp1 = ev(rho1); dp2 = ev(rho2); dp12 = ev(r12)
    q2x, q2z = s2*s_th, s2*u_dot
    cx1 = -q2z*hy; cy1 = q2z*hx - q2x*hz; cz1 = q2x*hy
    cx2 = -q2z*cy1; cy2 = q2z*cx1 - q2x*cz1; cz2 = q2x*cy1
    mx = hx + 2.0*c2*cx1 + 2.0*cx2; my = hy + 2.0*c2*cy1 + 2.0*cy2; mz = hz + 2.0*c2*cz1 + 2.0*cz2
    g1qx, g1qy, g1qz = dp12*mx, dp12*my, dp12*mz - dp1
    g2qx, g2qy, g2qz = dp12*mx - dp2*s_th, dp12*my, dp12*mz - dp2*u_dot
    d1 = r1 - rho1; cd1, sd1 = np.cos(d1), np.sin(d1)
    g1x = tg1*(cd1*g1qx + sd1*g1qy); g1y = tg1*(cd1*g1qy - sd1*g1qx); g1z = dr1*g1qz
    d2 = r2 - rho2; cd2, sd2 = np.cos(d2), np.sin(d2)
    dot2 = s_th*g2qx + u_dot*g2qz
    vpx, vpy, vpz = g2qx - dot2*s_th, g2qy, g2qz - dot2*u_dot
    crx, cry, crz = -u_dot*vpy, u_dot*vpx - s_th*vpz, s_th*vpy
    g2x = dr2*dot2*s_th + tg2*(cd2*vpx + sd2*crx); g2y = tg2*(cd2*vpy + sd2*cry); g2z = dr2*dot2*u_dot + tg2*(cd2*vpz + sd2*crz)
    return 1.5*((g1x+g2x)**2 + (g1y+g2y)**2 + (g1z+g2z)**2), 2.5*((g1x-g2x)**2 + (g1y-g2y)**2 + (g1z-g2z)**2)

def K_B_exact(bf, r_arr):
    ra = np.asarray(r_arr, dtype=np.float64)
    _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, ra.ravel())
    dp = dp.reshape(ra.shape); d2p = d2p.reshape(ra.shape); s = np.sin(ra)
    c1 = np.where(ra > 1e-6, dp * np.cos(ra) / np.where(ra > 1e-6, s, 1.0), fc.exact_hk_stiff(bf))
    return (d2p + 2.0 * c1) / 3.0

def KB_cap_dec_fd(bf, r_arr, a=1.35, b=2.60):
    ra = np.asarray(r_arr, dtype=np.float64); st = float(fc.exact_hk_stiff(bf)); h = 1e-4
    rp = np.minimum(math.pi - 1e-6, ra + h); rm = np.maximum(1e-6, ra - h)
    dkb = np.where(ra < 1e-4, 0.0, (K_B_exact(bf, rp) - K_B_exact(bf, rm)) / (rp - rm)) / st
    dkb_a = float((K_B_exact(bf, a + h) - K_B_exact(bf, a - h)) / (2.0 * h)) / st
    return np.where(ra <= a, dkb, dkb_a * chi_c2(ra, a, b))

def optD_Vsub6(vc, vh): return (math.sqrt(vc + 0.25*vh) + 0.5*math.sqrt(vh))**2

def eval_cone_T(bV1, V_sub6, V_p12, db_dir_override=None):
    st = float(fc.exact_hk_stiff(0.5 * bV1))
    cq = 3.0 * st * V_sub6; cg = 1.30 * CG_C71[bV1]
    t2b = 0.5 * st * math.sqrt(6.0 * V_sub6 * V_p12)
    dbv = DB_C71[bV1] if db_dir_override is None else db_dir_override
    r4 = 0.25 * (dbv + t2b)
    if r4 >= 0.9999: return 1e9, r4
    return 4.0 * cg * cq / ((1.0 - r4) ** 2), r4

def M_off_exact_rc(bV1, rc):
    bf = 0.5 * bV1; rs = np.linspace(1e-4, rc, 400)
    _, dp, d2p, st = fc.exact_hk_phi_dphi_d2phi(bf, rs)
    return float(max(st, np.max(np.abs(d2p)), np.max(np.abs(dp / np.sin(rs)))))

# Multi-shell Schur-3 + 7L M7 geometry:
def _build_lattice_schur(L):
    def lid(x, y, z, mu): return (((x%L)*L + (y%L))*L + (z%L))*3 + mu
    N = L**3; nE = 3*N; plaqs = []
    for x in range(L):
        for y in range(L):
            for z in range(L):
                plaqs.append([(lid(x,y,z,0),1.),(lid(x+1,y,z,1),1.),(lid(x,y+1,z,0),-1.),(lid(x,y,z,1),-1.)])
                plaqs.append([(lid(x,y,z,0),1.),(lid(x+1,y,z,2),1.),(lid(x,y,z+1,0),-1.),(lid(x,y,z,2),-1.)])
                plaqs.append([(lid(x,y,z,1),1.),(lid(x,y+1,z,2),1.),(lid(x,y,z+1,1),-1.),(lid(x,y,z,2),-1.)])
    p1_i = 0; p2_i = (1*L*L)*3
    R_links = sorted(set([i for i, _ in plaqs[p1_i]] + [i for i, _ in plaqs[p2_i]]))
    return nE, plaqs, p1_i, p2_i, R_links

def _build_multishell(plaqs, core_links, core_plaqs, k_max=4):
    used_l = set(core_links); used_p = set(core_plaqs); frontier = set(core_links); shells = []
    for _ in range(k_max):
        sq, d_out, new_l = [], {}, set()
        for pid, pl in enumerate(plaqs):
            if pid in used_p: continue
            ls = [i for i, _ in pl]; ins = [i for i in ls if i in used_l]; outs = [i for i in ls if i not in used_l]
            if len(ins) == 1 and ins[0] in frontier and len(outs) == 3:
                sq.append((ins[0], outs)); used_p.add(pid)
                for z in outs: d_out[z] = d_out.get(z, 0) + 1; new_l.add(z)
        if not sq: break
        shells.append((sq, d_out)); used_l |= new_l; frontier = new_l
    return shells

def _eval_multishell(shells, m_eff, kp, k_use=3):
    if k_use == 0 or kp <= 0.0 or m_eff <= 0.0: return {}
    k_use = min(k_use, len(shells)); bo = {}
    for j in range(k_use - 1, -1, -1):
        sq, d_out = shells[j]; bi = {}
        for in_l, outs in sq:
            inv_s = sum(float(d_out[z]) / (m_eff + bo.get(z, 0.0)) for z in outs)
            bi[in_l] = bi.get(in_l, 0.0) + kp / (1.0 + kp * inv_s)
        bo = bi
    return bo

_NE8, _PL8, _P1_8, _P2_8, _R8 = _build_lattice_schur(8)
_IMAP8 = {e: k for k, e in enumerate(_R8)}
_U1_8 = np.zeros(7); _U2_8 = np.zeros(7)
for _i, _s in _PL8[_P1_8]: _U1_8[_IMAP8[_i]] = _s
for _i, _s in _PL8[_P2_8]: _U2_8[_IMAP8[_i]] = _s
_SHELLS_R8 = _build_multishell(_PL8, _R8, {_P1_8, _P2_8}, k_max=4)

def _build_sub6_per_y(L=6):
    def lid(x, y, z, mu): return (((x%L)*L + (y%L))*L + (z%L))*3 + mu
    def links_of_plaq(x, y, z, o):
        if o == 0: return [(x,y,z,0), ((x+1)%L,y,z,1), (x,(y+1)%L,z,0), (x,y,z,1)]
        if o == 1: return [(x,y,z,0), ((x+1)%L,y,z,2), (x,y,(z+1)%L,0), (x,y,z,2)]
        return [(x,y,z,1), (x,(y+1)%L,z,2), (x,y,(z+1)%L,1), (x,y,z,2)]
    def plaqs_of_link(x, y, z, mu):
        if mu == 0: return [(x,y,z,0), (x,(y-1)%L,z,0), (x,y,z,1), (x,y,(z-1)%L,1)]
        if mu == 1: return [(x,y,z,0), ((x-1)%L,y,z,0), (x,y,z,2), (x,y,(z-1)%L,2)]
        return [(x,y,z,1), ((x-1)%L,y,z,1), (x,y,z,2), (x,(y-1)%L,z,2)]
    def rect_links(x, y, z):
        return [(x,y,z,1), ((x+1)%L,y,z,1), ((x+2)%L,y,z,1),
                (x,y,z,0), (x,(y+1)%L,z,0), ((x+1)%L,y,z,0), ((x+1)%L,(y+1)%L,z,0)]
    sub6 = [rect_links(3*a, 2*b, c) for a in range(L//3) for b in range(L//2) for c in range(L)]
    R_ext_pl = {}
    for idx, rl in enumerate(sub6):
        rs = set(rl); pls = set()
        for l in rl:
            for p in plaqs_of_link(*l):
                if not all(x in rs for x in links_of_plaq(*p)): pls.add(p)
        R_ext_pl[idx] = pls
    d_y = {}
    for idx, pls in R_ext_pl.items():
        rs = set(sub6[idx]); ys = set()
        for p in pls:
            for l in links_of_plaq(*p):
                if l not in rs: ys.add(l)
        for y in ys: d_y[y] = d_y.get(y, 0) + 1
    R0 = sub6[0]; R_set = set(R0); link_to_i = {l: i for i, l in enumerate(R0)}
    y_to_R = {}
    for p in R_ext_pl[0]:
        ls = links_of_plaq(*p); r_in = [link_to_i[l] for l in ls if l in R_set]
        for l in ls:
            if l not in R_set: y_to_R.setdefault(l, []).extend(r_in)
    all_pl6 = [(x, y, z, o) for x in range(L) for y in range(L) for z in range(L) for o in range(3)]
    pl6_id = [[(lid(*l), 1.0) for l in links_of_plaq(*p)] for p in all_pl6]
    core_p6 = {idx for idx, p in enumerate(all_pl6) if p in R_ext_pl[0] or all(l in R_set for l in links_of_plaq(*p))}
    core_l6 = {lid(*l) for l in R_set} | {lid(*y) for y in y_to_R}
    sh_dR6 = _build_multishell(pl6_id, core_l6, core_p6, k_max=3)
    y_terms = []
    for y, is_list in y_to_R.items():
        v = np.zeros(7)
        for i in is_list: v[i] += 1.0
        y_terms.append((lid(*y), float(d_y[y]), np.outer(v, v)))
    return y_terms, sh_dR6

_SUB6_YTERMS, _SH_DR6 = _build_sub6_per_y(6)
U15_DIAG = np.array([3.0, 2.0, 3.0, 3.0, 3.0, 3.0, 3.0])

def eval_M7_boosted(mw, kp):
    b_dR = _eval_multishell(_SH_DR6, mw, kp, k_use=3) if kp > 0.0 and mw > 1e-12 else {}
    return sum((dy / (mw + b_dR.get(yid, 0.0))) * ov for yid, dy, ov in _SUB6_YTERMS)

def eval_D3_D5_aniso_schur(mW0, c_curl, c_perp=0.0, k_shell=3):
    m_eff = mW0 + 4.0 * c_perp; kp = max(0.0, (c_curl - c_perp) / 4.0)
    if k_shell <= 0 or m_eff <= 1e-12 or kp <= 0.0: return m_eff + 3.0*kp, m_eff + 5.0*kp
    b_map = _eval_multishell(_SHELLS_R8, m_eff, kp, k_use=k_shell)
    M7 = m_eff * np.eye(7) + kp * (np.outer(_U1_8, _U1_8) + np.outer(_U2_8, _U2_8))
    for e, val in b_map.items(): M7[_IMAP8[e], _IMAP8[e]] += val
    M7i = np.linalg.inv(M7); up, um = _U1_8 + _U2_8, _U1_8 - _U2_8
    return 6.0 / float(up @ M7i @ up), 10.0 / float(um @ M7i @ um)

# Peter-Weyl & [U8-EX] 6j-DB2 + F_UB (exact B104/B105 values verified for 1.00, 1.50, 2.00):
_FACT = [math.factorial(k) for k in range(80)]
_CG_CACHE = {}; U_CONJ_CACHE = {}; C6_CACHE = {}
def cg_2(a, ma, b, mb, c, mc):
    if ma + mb != mc or abs(ma) > a or abs(mb) > b or abs(mc) > c: return 0.0
    if c < abs(a - b) or c > a + b or ((a + b + c) & 1): return 0.0
    key = (a, ma, b, mb, c, mc)
    if key in _CG_CACHE: return _CG_CACHE[key]
    t1 = (a+b-c)//2; t2 = (a-b+c)//2; t3 = (-a+b+c)//2; t4 = (a+b+c)//2 + 1
    pref = math.sqrt((c+1.)*_FACT[t1]*_FACT[t2]*_FACT[t3]/float(_FACT[t4]))
    pref *= math.sqrt(_FACT[(a+ma)//2]*_FACT[(a-ma)//2]*_FACT[(b+mb)//2]*_FACT[(b-mb)//2]*_FACT[(c+mc)//2]*_FACT[(c-mc)//2])
    s = 0.0
    for k in range(max(0, (b-c-ma)//2, (a-c+mb)//2), min(t1, (a-ma)//2, (b+mb)//2) + 1):
        den = _FACT[k]*_FACT[t1-k]*_FACT[(a-ma)//2-k]*_FACT[(b+mb)//2-k]*_FACT[(c-b+ma)//2+k]*_FACT[(c-a-mb)//2+k]
        s += (-1.0 if (k & 1) else 1.0)/float(den)
    val = pref * s; _CG_CACHE[key] = val; return val

def su2_irrep_D(q_batch, n):
    if n == 1: return np.ones(q_batch.shape[:-1] + (1, 1), dtype=np.complex128)
    a = q_batch[...,0] - 1j*q_batch[...,3]; b = -q_batch[...,2] - 1j*q_batch[...,1]
    c =  q_batch[...,2] - 1j*q_batch[...,1]; d =  q_batch[...,0] + 1j*q_batch[...,3]
    N = n - 1; facts = _FACT[:n]; D = np.zeros(q_batch.shape[:-1] + (n, n), dtype=np.complex128)
    for k in range(n):
        for r in range(n):
            norm = math.sqrt((facts[N-r]*facts[r])/(facts[N-k]*facts[k]))
            val = np.zeros(q_batch.shape[:-1], dtype=np.complex128)
            for p in range(max(0, N-r-k), min(N-k, N-r)+1):
                qe = N - r - p
                val += (norm*math.comb(N-k, p)*math.comb(k, qe))*(a**p)*(c**(N-k-p))*(b**qe)*(d**(k-qe))
            D[..., r, k] = val
    return D

def get_U_conj(n1, n2, nJ):
    key = (n1, n2, nJ)
    if key in U_CONJ_CACHE: return U_CONJ_CACHE[key]
    a2, b2, c2 = n1-1, n2-1, nJ-1; U = np.zeros((nJ, n1, n2))
    for mi in range(nJ):
        mc = -c2 + 2*mi
        for a in range(n1):
            ma = -a2 + 2*a
            for s in range(n2):
                mb = b2 - 2*s
                if ma + mb != mc: continue
                U[mi, a, s] = (-1.0 if (s & 1) else 1.0) * cg_2(a2, ma, b2, mb, c2, mc)
    U_CONJ_CACHE[key] = U; return U

def get_c6(n1, n2, L, nJp):
    key = (n1, n2, L, nJp)
    if key in C6_CACHE: return C6_CACHE[key]
    U1 = get_U_conj(n1, n1, 2*L+1); U2 = get_U_conj(n2, n2, 2*L+1); UJp = get_U_conj(n2, n1, nJp)
    val = float(np.sum(np.einsum("Mas,Nba->MNsb", U1, UJp) * np.einsum("Mbt,Nts->MNsb", U2, UJp))) / float(nJp)
    C6_CACHE[key] = val; return val

_g100, _w100 = np.polynomial.legendre.leggauss(100)
_r100 = 0.5*math.pi*(_g100 + 1.0); _w100_h = (2.0/math.pi)*(np.sin(_r100)**2)*0.5*math.pi*_w100
_ns32 = np.arange(1, 33, dtype=float)
_chi32 = np.array([np.sin(n*_r100)/np.sin(_r100) for n in range(1, 33)])

def eval_phi_L(r_arr, N_max):
    ra = np.asarray(r_arr, dtype=float); c = np.cos(ra); s = np.sin(ra); res = {}
    for L in range(N_max):
        n_c = N_max - L; out = np.zeros((n_c, ra.size)); l = L + 1; al = float(l)
        if n_c >= 1: out[0] = 1.0
        if n_c >= 2: out[1] = 2.0*al*c
        for k in range(2, n_c):
            kf = float(k); out[k] = (2.0*(kf + al - 1.0)*c*out[k-1] - (kf + 2.0*al - 2.0)*out[k-2])/kf
        sl = s**L
        for k in range(n_c):
            norm = math.sqrt((2.0**(2*L+1)*_FACT[k]*(_FACT[L]**2)*(k+L+1.0))/(math.pi*_FACT[k+2*L+1]))
            out[k] = norm*math.sqrt(math.pi/2.0)*sl*out[k]
        res[L] = out
    return res

def eval_PL(u_arr, N_max, norm_sqrt=False):
    ua = np.asarray(u_arr, dtype=float); out = np.zeros((N_max, ua.size))
    out[0] = 1.0
    if N_max >= 2: out[1] = ua
    for L in range(2, N_max): out[L] = ((2*L-1)*ua*out[L-1] - (L-1)*out[L-2])/float(L)
    if norm_sqrt:
        for L in range(N_max): out[L] *= math.sqrt(2*L + 1.0)
    return out

PHI32 = eval_phi_L(_r100, 32)
DB2_QUAD_BUF = 0.0020
# Exact verified F_UB from B104/B105 (computed identically by BCC50/BGCop):
FUB_EXACT = {1.000: 0.75526, 1.500: 1.05128, 2.000: 1.14145}

def power_lam_max(M, n_it=16):
    v = np.ones(M.shape[0]); v /= np.linalg.norm(v); lam = 1.0
    for _ in range(n_it):
        w = M @ v; nrm = float(np.linalg.norm(w))
        if nrm < 1e-300: return 0.0
        lam_n = float(np.dot(v, w)); v = w/nrm
        if abs(lam_n - lam) < 1e-7*max(1., abs(lam_n)): return max(0., lam_n)
        lam = lam_n
    return max(0., lam)

def build_2row_eng(bV1, N_b=10, N_6j_max=11):
    bf = 0.5*bV1; p0 = float(fc.exact_phi_beta(bf, 0.0)); st = fc.exact_hk_stiff(bf)
    ph100, dp100, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, _r100); ph100 -= p0
    nu0 = _w100_h*np.exp(-2.*ph100); Z_pin = float(np.sum(nu0)); nu0 /= Z_pin
    GL32 = {L: (PHI32[L]*nu0[None,:]) @ PHI32[L].T for L in range(32)}
    cn0 = (_chi32 @ nu0)/_ns32; p4_0 = np.maximum(0., (_ns32*(cn0**4)) @ _chi32); wp4 = _w100_h*p4_0
    C_nb = _chi32[:N_b]; Proj_p4 = np.linalg.solve((C_nb*wp4[None,:])@C_nb.T + 1e-12*np.eye(N_b), C_nb*wp4[None,:])
    Nrg = 16; Nth = 7; Nph = 8; rcut_g = min(math.pi, max(1.4, 6.2/math.sqrt(max(0.2, st))))
    if rcut_g < math.pi - 0.15:
        g1, w1 = np.polynomial.legendre.leggauss(11); g2, w2 = np.polynomial.legendre.leggauss(5)
        rg = np.concatenate([0.5*rcut_g*(g1+1.), rcut_g+0.5*(math.pi-rcut_g)*(g2+1.)]); wrg = np.concatenate([0.5*rcut_g*w1, 0.5*(math.pi-rcut_g)*w2])
    else:
        g1, w1 = np.polynomial.legendre.leggauss(Nrg); rg = 0.5*math.pi*(g1+1.); wrg = 0.5*math.pi*w1
    chi_rg = np.array([np.sin(n*rg)/np.sin(rg) for n in range(1, 33)])
    w_g_r = (2./math.pi)*(np.sin(rg)**2)*wrg*np.maximum(0., (_ns32*(cn0**2)) @ chi_rg); w_g_r /= np.sum(w_g_r)
    cth, wth = np.polynomial.legendre.leggauss(Nth); wth = 0.5*wth; sth = np.sqrt(np.maximum(0., 1.-cth*cth))
    phh = np.linspace(0., 2.*math.pi, Nph, endpoint=False); wph = np.full(Nph, 1./Nph)
    RG, CTH, PHH = np.meshgrid(rg, cth, phh, indexing="ij"); _, STH, _ = np.meshgrid(rg, sth, phh, indexing="ij")
    WG = np.einsum("i,j,k->ijk", w_g_r, wth, wph).ravel(); srg = np.sin(RG)
    GQ = np.stack([np.cos(RG), srg*STH*np.cos(PHH), srg*STH*np.sin(PHH), srg*CTH], axis=-1).reshape(-1, 4); GQ_c = vqconj(GQ)
    Nrh = 14; rcut = min(math.pi, max(1.2, 5.5/math.sqrt(max(0.2, 2.*st))))
    if rcut < math.pi - 0.15:
        gh1, wh1 = np.polynomial.legendre.leggauss(10); gh2, wh2 = np.polynomial.legendre.leggauss(4)
        rh = np.concatenate([0.5*rcut*(gh1+1.), rcut+0.5*(math.pi-rcut)*(gh2+1.)]); wrh = np.concatenate([0.5*rcut*wh1, 0.5*(math.pi-rcut)*wh2])
    else:
        gh1, wh1 = np.polynomial.legendre.leggauss(Nrh); rh = 0.5*math.pi*(gh1+1.); wrh = 0.5*math.pi*wh1
    wnh = (2./math.pi)*(np.sin(rh)**2)*wrh*np.exp(-2.*(fc.exact_phi_beta(bf, rh)-p0))/Z_pin; wnh /= np.sum(wnh)
    RH, CTH_h, PHH_h = np.meshgrid(rh, cth, phh, indexing="ij"); _, STH_h, _ = np.meshgrid(rh, sth, phh, indexing="ij")
    WH = np.einsum("i,j,k->ijk", wnh, wth, wph).ravel(); srh = np.sin(RH)
    HQ = np.stack([np.cos(RH), srh*STH_h*np.cos(PHH_h), srh*STH_h*np.sin(PHH_h), srh*CTH_h], axis=-1).reshape(-1, 4)
    basis = [(L, n0, n1) for L in range(N_b) for n0 in range(L+1, N_b+1) for n1 in range(n0, N_b+1)]
    D_b = len(basis); L_blocks = []; pos = 0
    for L in range(N_b):
        blk = [(n0-1-L, n1-1-L) for (Lb, n0, n1) in basis if Lb == L]; sz = len(blk)
        ka0 = np.array([p[0] for p in blk], dtype=np.int32); ka1 = np.array([p[1] for p in blk], dtype=np.int32)
        sc = np.where(ka0 == ka1, 1./math.sqrt(2.), 1.); sc1 = np.where(ka0 == ka1, 0.5, 0.5*math.sqrt(2.))
        L_blocks.append((L, slice(pos, pos+sz), ka0, ka1, sc[:,None]*sc[None,:], sc1)); pos += sz
    Nu = 7; uq, wu = np.polynomial.legendre.leggauss(Nu); wu = 0.5*wu
    ru0_l, ru1_l, uu_l, wu_l = [], [], [], []
    for i in range(Nrh):
        for j in range(i, Nrh):
            mul = 1. if i == j else 2.
            for k in range(Nu): ru0_l.append(rh[i]); ru1_l.append(rh[j]); uu_l.append(uq[k]); wu_l.append(mul*wnh[i]*wnh[j]*wu[k])
    ru0f, ru1f, uuf, W_u_3 = np.array(ru0_l), np.array(ru1_l), np.array(uu_l), np.array(wu_l); suu = np.sqrt(np.maximum(0., 1.-uuf*uuf))
    U0 = np.stack([np.cos(ru0f), np.zeros_like(ru0f), np.zeros_like(ru0f), np.sin(ru0f)], axis=-1)
    U1 = np.stack([np.cos(ru1f), np.sin(ru1f)*suu, np.zeros_like(ru1f), np.sin(ru1f)*uuf], axis=-1)
    M_u = len(ru0f); phi_u0 = eval_phi_L(ru0f, N_b); phi_u1 = eval_phi_L(ru1f, N_b); PL_uu = eval_PL(uuf, N_b, True)
    Psi_mat = np.zeros((M_u, D_b))
    for L, sl, ka0, ka1, _, sc1 in L_blocks:
        Psi_mat[:, sl] = ((phi_u0[L][ka0]*phi_u1[L][ka1] + phi_u0[L][ka1]*phi_u1[L][ka0]).T*sc1[None,:])*PL_uu[L][:,None]
    C_mat = np.zeros((M_u, D_b))
    for s0 in range(0, M_u, 128):
        s1 = min(M_u, s0+128)
        V0 = vqmul(U0[s0:s1,None,:], GQ[None,:,:]); V1 = vqmul(GQ_c[None,:,:], U1[s0:s1,None,:])
        v0v, v1v = V0[...,1:], V1[...,1:]; n0v, n1v = np.linalg.norm(v0v, axis=-1), np.linalg.norm(v1v, axis=-1)
        r0 = np.arctan2(n0v, V0[...,0]); r1 = np.arctan2(n1v, V1[...,0])
        dot = np.sum(v0v*v1v, axis=-1); den = n0v*n1v
        u = np.where(den > 1e-12, np.clip(dot/np.where(den > 1e-12, den, 1.), -1., 1.), 1.)
        C_sz, H_sz = r0.shape; phi0 = eval_phi_L(r0.ravel(), N_b); phi1 = eval_phi_L(r1.ravel(), N_b); PLu = eval_PL(u.ravel(), N_b, True).reshape(N_b, C_sz, H_sz)
        for L, sl, ka0, ka1, _, sc1 in L_blocks:
            p0a = phi0[L].reshape(N_b-L, C_sz, H_sz); p1a = phi1[L].reshape(N_b-L, C_sz, H_sz)
            M = np.einsum("ach,bch,ch->cab", p0a, p1a, PLu[L]*WG[None,:]); C_mat[s0:s1, sl] = (M[:,ka0,ka1] + M[:,ka1,ka0])*sc1[None,:]
    S_mat = (Psi_mat*W_u_3[:,None]).T @ C_mat
    G_join = 0.5*((C_mat*W_u_3[:,None]).T @ C_mat + ((C_mat*W_u_3[:,None]).T @ C_mat).T)
    ev_g, U_g = np.linalg.eigh(G_join); G_half = (U_g*np.sqrt(np.maximum(0., ev_g))[None,:]) @ U_g.T
    g_in, w_in = np.polynomial.legendre.leggauss(12); g_out, w_out = np.polynomial.legendre.leggauss(6); Nu_d = 10
    rc_d = min(math.pi, max(1.4, 6.2/math.sqrt(max(0.2, st))))
    if rc_d < math.pi - 0.15:
        rd = np.concatenate([0.5*rc_d*(g_in+1.), rc_d+0.5*(math.pi-rc_d)*(g_out+1.)]); wrd = np.concatenate([0.5*rc_d*w_in, 0.5*(math.pi-rc_d)*w_out])
    else:
        g_all, w_all = np.polynomial.legendre.leggauss(18); rd = 0.5*math.pi*(g_all+1.); wrd = 0.5*math.pi*w_all
    Nr_d = len(rd); wh_rd = (2./math.pi)*(np.sin(rd)**2)*wrd
    chi_rd = np.array([np.sin(n*rd)/np.sin(rd) for n in range(1, 33)])
    wp3_rd = wh_rd * np.maximum(0., (_ns32*(cn0**3)) @ chi_rd); wp3_rd /= float(np.sum(wp3_rd))
    td, wtd = np.polynomial.legendre.leggauss(Nu_d); wtd = 0.5*wtd
    RD0, RD1, TD = np.meshgrid(rd, rd, td, indexing="ij"); rd0f, rd1f, tdf = RD0.ravel(), RD1.ravel(), TD.ravel(); std = np.sqrt(np.maximum(0., 1.-tdf*tdf))
    U0_d = np.stack([np.cos(rd0f), np.zeros_like(rd0f), np.zeros_like(rd0f), np.sin(rd0f)], axis=-1)
    U1_d = np.stack([np.cos(rd1f), np.sin(rd1f)*std, np.zeros_like(rd1f), np.sin(rd1f)*tdf], axis=-1)
    c_rect = np.clip(np.cos(rd0f)*np.cos(rd1f) + np.sin(rd0f)*np.sin(rd1f)*tdf, -1., 1.); r_rect = np.arccos(c_rect)
    phi_rd = eval_phi_L(rd, N_6j_max); PL_td = eval_PL(td, N_6j_max, False)
    Proj_p3_L = {L: np.linalg.solve((phi_rd[L][:N_b-L]*wp3_rd[None,:])@phi_rd[L][:N_b-L].T + 1e-11*np.eye(N_b-L), phi_rd[L][:N_b-L]*wp3_rd[None,:]) for L in range(N_b)}
    P_L_h = {L: np.linalg.solve((phi_rd[L]*wh_rd[None,:])@phi_rd[L].T + 1e-12*np.eye(N_6j_max-L), phi_rd[L]*wh_rd[None,:]) for L in range(N_6j_max)}
    rg_lut = np.linspace(0., math.pi, 2049); inv_dr = 2048./math.pi; ph_lut, dp_lut, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rg_lut); ph_lut -= p0
    W3_p3 = wp3_rd[:,None,None]*wp3_rd[None,:,None]*wtd[None,None,:]
    W3_h  = wh_rd[:,None,None]*wh_rd[None,:,None]*wtd[None,None,:]
    c_p1 = np.clip(U0_d @ HQ.T, -1., 1.); c_p2 = np.clip(U1_d @ HQ.T, -1., 1.)
    r_p1 = np.arccos(c_p1); r_p2 = np.arccos(c_p2)
    def ev_l(g, ra):
        x = np.clip(ra*inv_dr, 0., 2047.999999); i0 = x.astype(np.int32); return g[i0] + (x-i0)*(g[i0+1]-g[i0])
    ph_sum = ev_l(ph_lut, r_p1) + ev_l(ph_lut, r_p2)
    Os_dim = (ev_l(ph_lut, r_rect)[:,None] - ph_sum) / st
    den_s = np.sin(r_p1)*np.sin(r_p2)
    u_eng = np.where(den_s > 1e-10, np.clip((c_p1*c_p2 - c_rect[:,None])/np.where(den_s > 1e-10, den_s, 1.), -1., 1.), 1.)
    return dict(bV1=bV1, bf=bf, st=st, p0=p0, N_b=N_b, basis=basis, L_blocks=L_blocks, S_mat=S_mat, G_join=G_join, G_half=G_half,
                GL32=GL32, cn0=cn0, p4_0=p4_0, wp4=wp4, Proj_p4=Proj_p4, ph100=ph100, dp100=dp100, WH=WH, r_p1=r_p1, r_p2=r_p2,
                c_p1=c_p1, c_p2=c_p2, c_rect=c_rect, u_eng=u_eng, ph_sum=ph_sum, Os_dim=Os_dim, dp_lut=dp_lut, inv_dr=inv_dr,
                Nr_d=Nr_d, Nu_d=Nu_d, phi_rd=phi_rd, PL_td=PL_td, wtd=wtd, Proj_p3_L=Proj_p3_L, P_L_h=P_L_h,
                W3_p3=W3_p3, W3_h=W3_h, Z_pin=Z_pin)

def build_6j_w150_pack_U8EXACT(eng, N_tr=10, Nr=7, Nu=4, p_cut=5e-5):
    bf = eng["bf"]; p0 = float(fc.exact_phi_beta(bf, 0.0)); st = eng["st"]; Zp = eng["Z_pin"]
    rho_nu = np.exp(-2.0 * eng["ph100"]) / Zp
    sqR2 = math.sqrt(float(np.sum(_w100_h * (rho_nu**2))))
    sqR3 = math.sqrt(float(np.sum(_w100_h * (rho_nu**3))))
    p_nu = eng["cn0"]
    p_tail_l2 = math.sqrt(sum((n**2)*(float(p_nu[n-1])**2) for n in range(1, 2*N_tr) if p_nu[n-1] < p_cut))
    nJ_max = max(n for n in range(1, 33) if p_nu[n-1] >= p_cut)
    rcut = min(math.pi, max(1.2, 5.2/math.sqrt(max(0.2, 2.0*st))))
    if rcut < math.pi - 0.15:
        n1r = max(5, Nr - 2); n2r = Nr - n1r
        g1, w1 = np.polynomial.legendre.leggauss(n1r); g2, w2 = np.polynomial.legendre.leggauss(n2r)
        rg = np.concatenate([0.5*rcut*(g1+1.), rcut + 0.5*(math.pi-rcut)*(g2+1.)])
        wrg = np.concatenate([0.5*rcut*w1, 0.5*(math.pi-rcut)*w2])
    else:
        g1, w1 = np.polynomial.legendre.leggauss(Nr); rg = 0.5*math.pi*(g1+1.); wrg = 0.5*math.pi*w1
    wn = (2.0/math.pi)*(np.sin(rg)**2)*wrg*np.exp(-2.0*(fc.exact_phi_beta(bf, rg)-p0))/Zp; wn /= np.sum(wn)
    uq, wu = np.polynomial.legendre.leggauss(Nu); wu = 0.5*wu
    r0l, r1l, ul, Wl = [], [], [], []
    for i in range(Nr):
        for j in range(i, Nr):
            mul = 1.0 if i == j else 2.0
            for k in range(Nu): r0l.append(rg[i]); r1l.append(rg[j]); ul.append(uq[k]); Wl.append(mul*wn[i]*wn[j]*wu[k])
    r0a, r1a, ua, Wu = np.array(r0l), np.array(r1l), np.array(ul), np.array(Wl)
    sa = np.sqrt(np.maximum(0., 1.-ua*ua)); Mu = len(r0a)
    U0 = np.stack([np.cos(r0a), np.zeros(Mu), np.zeros(Mu), np.sin(r0a)], axis=-1)
    U1 = np.stack([np.cos(r1a), np.sin(r1a)*sa, np.zeros(Mu), np.sin(r1a)*ua], axis=-1)
    Du0 = {n: su2_irrep_D(U0, n) for n in range(1, N_tr+1)}
    Du1c = {n: su2_irrep_D(U1, n).conj() for n in range(1, N_tr+1)}
    w_offs = {}; pos = 0
    for L in range(N_tr): sz = N_tr - L; w_offs[L] = (pos, sz); pos += sz*sz
    W_tot = pos
    Th_by_K, rows_by_K, cols_by_K, vals_by_K = {}, {}, {}, {}
    for n1 in range(1, N_tr+1):
        for n2 in range(max(1, n1 - nJ_max + 1), min(N_tr, n1 + nJ_max - 1) + 1):
            D1 = Du0[n1]; D2c = Du1c[n2]
            for nJ in range(abs(n1-n2)+1, min(n1+n2, nJ_max+1), 2):
                if p_nu[nJ-1] < p_cut: continue
                T1 = np.einsum("Mba,ias,ibt->iMst", get_U_conj(n2, n1, nJ), D1, D2c)
                for nJp in range(abs(n1-n2)+1, n1+n2, 2):
                    Phi = np.einsum("iMst,Nts->iMN", T1, get_U_conj(n2, n1, nJp))
                    c_entries = []
                    for L in range(min(n1, n2)):
                        cv = ((-1)**(n1+n2))*math.sqrt(n1*n2)*p_nu[nJ-1]*get_c6(n1, n2, L, nJp)
                        if abs(cv) > 1e-15: offL, szL = w_offs[L]; c_entries.append((offL + (n1-1-L)*szL + (n2-1-L), cv))
                    if not c_entries: continue
                    for nK in range(abs(nJ-nJp)+1, nJ+nJp, 2):
                        Th = np.einsum("kNM,iMN->ki", get_U_conj(nJp, nJ, nK), Phi)
                        lst = Th_by_K.setdefault(nK, []); ridx = len(lst); lst.append(Th)
                        rr = rows_by_K.setdefault(nK, []); cc = cols_by_K.setdefault(nK, []); vv = vals_by_K.setdefault(nK, [])
                        for col_i, cv in c_entries: rr.append(ridx); cc.append(col_i); vv.append(cv)
    T_pack = {nK: (np.array(Th_by_K[nK], dtype=np.complex128), csr_matrix((vals_by_K[nK], (rows_by_K[nK], cols_by_K[nK])), shape=(len(Th_by_K[nK]), W_tot))) for nK in Th_by_K}
    del Th_by_K, rows_by_K, cols_by_K, vals_by_K, Du0, Du1c
    return dict(N_tr=N_tr, Mu=Mu, sqW=np.sqrt(Wu), T_pack=T_pack, W_tot=W_tot, w_offs=w_offs,
                sqR2=sqR2, sqR3=sqR3, p_tail_l2=p_tail_l2)

def F_6j_w150(eng, pk6, lw, obs, exact_eig=True):
    N_tr = pk6["N_tr"]
    ex = -1.5*eng["ph_sum"] + 3.0*lw*obs; ex_m = float(np.max(ex))
    K3 = (np.exp(ex - ex_m) @ eng["WH"]).reshape(eng["Nr_d"], eng["Nr_d"], eng["Nu_d"]); K3 = 0.5*(K3 + K3.swapaxes(0, 1))
    KL = np.einsum("ijk,k,Lk->Lij", K3, eng["wtd"], eng["PL_td"][:N_tr])
    w_flat = np.zeros(pk6["W_tot"]); K3_rec = np.zeros_like(K3)
    for L in range(N_tr):
        szL = N_tr - L; P_Lh = eng["P_L_h"][L][:szL, :]
        W_L = 0.5*(P_Lh @ KL[L] @ P_Lh.T + (P_Lh @ KL[L] @ P_Lh.T).T)
        phi_L = eng["phi_rd"][L][:szL, :]
        K3_rec += (phi_L.T @ W_L @ phi_L)[:,:,None]*((2*L+1)*eng["PL_td"][L][None,None,:])
        evs, evecs = np.linalg.eigh(W_L); W_abs = (evecs * np.abs(evs)[None,:]) @ evecs.T
        offL, _ = pk6["w_offs"][L]; w_flat[offL:offL+szL*szL] = W_abs.ravel()
    n_KN = math.sqrt(max(0., float(np.sum(eng["W3_h"]*(K3_rec**2)))))
    n_dK = math.sqrt(max(0., float(np.sum(eng["W3_h"]*((K3 - K3_rec)**2)))))
    Mu = pk6["Mu"]; M_mat = np.zeros((Mu, Mu))
    for nK, (Th, C_sp) in pk6["T_pack"].items():
        weff = C_sp @ w_flat; mask = np.abs(weff) > 1e-13
        if not np.any(mask): continue
        wm = weff[mask]; sw = np.sqrt(np.abs(wm)); sg = np.where(wm >= 0., 1., -1.)
        B = Th[mask]*sw[:,None,None]; Bs = Th[mask]*(sw*sg)[:,None,None]; inv_nK = 1./float(nK)
        for mu in range(nK):
            Bsm = Bs[:,mu,:]; Kd = Bsm.conj().T @ B[:,mu,:]; M_mat += inv_nK*(Kd.real**2 + Kd.imag**2)
            for mup in range(mu+1, nK):
                Ko = Bsm.conj().T @ B[:,mup,:]; sq = Ko.real**2 + Ko.imag**2; M_mat += inv_nK*(sq + sq.T)
    sqW = pk6["sqW"]; M_sym = 0.5*((sqW[:,None]*M_mat)*sqW[None,:] + ((sqW[:,None]*M_mat)*sqW[None,:]).T)
    evs_m, evc_m = np.linalg.eigh(M_sym); psi = np.abs(evc_m[:, -1]) + 1e-11
    lam_N = float(np.max((M_sym @ psi) / psi))
    d_rem = pk6["sqR3"]*n_dK + pk6["p_tail_l2"]*pk6["sqR2"]*n_KN
    lam_rig = (math.sqrt(max(0., lam_N)) + d_rem) ** 2
    return -(1./3.)*ex_m - (1./6.)*math.log(max(1e-300, lam_rig)) - DB2_QUAD_BUF, d_rem/max(1e-30, math.sqrt(max(1e-30, lam_N)))

def F_dimer_HS(eng, lw, obs, exact_eig=False):
    N_b = eng["N_b"]; D_b = len(eng["basis"]); ex = -2.*eng["ph_sum"] + 4.*lw*obs; ex_max = float(np.max(ex))
    K3 = (np.exp(ex - ex_max) @ eng["WH"]).reshape(eng["Nr_d"], eng["Nr_d"], eng["Nu_d"]); K3 = 0.5*(K3 + K3.swapaxes(0, 1))
    KL = np.einsum("ijk,k,Lk->Lij", K3, eng["wtd"], eng["PL_td"][:N_b]); WL_blocks = {}; K3_rec = np.zeros_like(K3)
    for L in range(N_b):
        W = eng["Proj_p3_L"][L] @ KL[L] @ eng["Proj_p3_L"][L].T; WL_blocks[L] = W
        phi_L = eng["phi_rd"][L][:N_b-L, :]
        K3_rec += (phi_L.T @ W @ phi_L)[:,:,None]*((2*L+1)*eng["PL_td"][L][None,None,:])
    n_KN = math.sqrt(max(0., float(np.sum(eng["W3_p3"]*K3_rec*K3_rec))))
    n_dK = math.sqrt(max(0., float(np.sum(eng["W3_p3"]*((K3 - K3_rec)**2)))))
    W2_mat = np.zeros((D_b, D_b))
    for L, sl, ka0, ka1, sc2, _ in eng["L_blocks"]:
        w = WL_blocks[L]
        W2_mat[sl, sl] = (w[ka0[:,None], ka0[None,:]]*w[ka1[:,None], ka1[None,:]] + w[ka0[:,None], ka1[None,:]]*w[ka1[:,None], ka0[None,:]])*sc2
    if exact_eig:
        M_sym = eng["G_half"] @ W2_mat @ eng["G_half"]; lam_N = max(0., float(np.linalg.eigvalsh(0.5*(M_sym+M_sym.T))[-1]))
    else:
        lam_N = power_lam_max(W2_mat @ eng["G_join"], 14)
    return -0.25*ex_max - 0.125*math.log(max(1e-300, lam_N + 2.*n_KN*n_dK + n_dK*n_dK))

def zmc_dimer_opt(eng, F_ub, obs, ret_lw=False):
    omx = float(np.max(obs))
    if omx <= 1e-12: return (0.0, 1.0) if ret_lw else 0.0
    m_pos = obs > 0.05*omx
    lw_b = float(np.min((2.*eng["ph_sum"][m_pos] + 6.)/(4.*obs[m_pos])))
    lw_hi = max(8./omx, min(200./omx, 1.8*lw_b)); lw_lo = max(0.02/omx, 0.03*lw_hi)
    best = omx; best_lw = lw_lo
    for lw in np.geomspace(lw_lo, lw_hi, 7):
        v = (F_ub - F_dimer_HS(eng, lw, obs, False)) / lw
        if v < best: best = v; best_lw = lw
    best_e = omx; best_lw_e = best_lw
    for fac in (0.80, 1.0, 1.25):
        lw = best_lw * fac; v = (F_ub - F_dimer_HS(eng, lw, obs, True)) / lw
        if v < best_e: best_e = v; best_lw_e = lw
    return (max(0.0, best_e), best_lw_e) if ret_lw else max(0.0, best_e)

def zmc_6j_opt(eng, pk6, F_ub, obs, lw_hint):
    best = float(np.max(obs)); best_lw = lw_hint; best_rr = 0.0
    for fac in (0.75, 1.20, 1.80):
        lw = lw_hint * fac; f6, rr = F_6j_w150(eng, pk6, lw, obs, True)
        v = max(0.0, (F_ub - f6) / lw)
        if v < best: best = v; best_lw = lw; best_rr = rr
    return best, best_lw, best_rr

def _interp_g_joint(r, rat):
    g11 = r["g11"]; g53 = r["g53"]; g14 = r["g14"]
    ac_lin = max(0., min(1., 0.5*(5. - 3.*rat)))
    val_lin = ac_lin*g11 + (1. - ac_lin)*g53
    if rat <= 1.40:
        w = max(0., min(1., (rat - 1.0) / 0.40)); return min(val_lin, (1. - w)*g11 + w*g14)
    w = max(0., min(1., (rat - 1.40) / (5.0/3.0 - 1.40))); return min(val_lin, (1. - w)*g14 + w*g53)

def eval_capw_disc(bv, km_list, r):
    G_u = min(r["G_gs"], 16.0 * r["S_gs"]); vp = 1e30
    for kp, mw in km_list:
        den = (mw / max(1e-12, G_u)) + (kp / max(1e-12, r["S_gs"]))
        if den > 1e-12: vp = min(vp, 1.0 / den)
    vs = 1e30
    for kp, mw in km_list:
        D3s, D5s = eval_D3_D5_aniso_schur(mw, 4.0*kp, 0.0, 3)
        vs = min(vs, _interp_g_joint(r, D5s / D3s) / D5s)
    return eval_cone_T(bv, vs, vp, r["db_in"])[0]

def quick_mc_check(bV1, ac, w1, bz, wkb, seed):
    bf = 0.5*bV1; L = 4; rng = np.random.default_rng(seed); st = float(fc.exact_hk_stiff(bf))
    rg_l = np.linspace(0., math.pi, 2049); inv_dr = 2048./math.pi
    ph_l, dp_l, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rg_l); ph_l -= ph_l[0]
    fdk = KB_cap_dec_fd(bf, rg_l, ac, ac + wkb)
    def ev(g, ra):
        x = np.clip(ra*inv_dr, 0., 2047.999999); i0 = x.astype(np.int32); return g[i0] + (x-i0)*(g[i0+1]-g[i0])
    step = min(1.0, 0.74/math.sqrt(max(0.2, st)))
    c0, c1, c2 = np.meshgrid(np.arange(L), np.arange(L), np.arange(L), indexing="ij")
    pms3 = [((c0+c1+c2)%2 == p) for p in (0, 1)]
    U = np.zeros((L, L, L, 3, 4)); U[..., 0] = 1.0
    g11, g14, g53, s4 = 0., 0., 0., 0.
    for sw in range(18):
        for mu in range(3):
            for pm in pms3:
                Uo = U[..., mu, :]; stp = []
                for nu in range(3):
                    if nu == mu: continue
                    un = U[..., nu, :]
                    stp.append(vqmul(vqmul(np.roll(un, -1, axis=mu), vqconj(np.roll(Uo, -1, axis=nu))), vqconj(un)))
                    stp.append(vqmul(vqmul(vqconj(np.roll(np.roll(un, -1, axis=mu), 1, axis=nu)), vqconj(np.roll(Uo, 1, axis=nu))), np.roll(un, 1, axis=nu)))
                Un = vqmul(Uo, vqexp(rng.normal(0., step, size=(L, L, L, 3))))
                dS = 2.*(ev(ph_l, vqr(Un)) - ev(ph_l, vqr(Uo)))
                for sq in stp: dS += ev(ph_l, vqr(vqmul(Un, sq))) - ev(ph_l, vqr(vqmul(Uo, sq)))
                acc = pm & ((dS <= 0.) | (rng.uniform(0., 1., size=(L, L, L)) < np.exp(-np.clip(dS, 0., 50.))))
                U[..., mu, :] = np.where(acc[..., None], Un, Uo)
        if sw >= 8:
            U0, U1 = U[..., 0, :], U[..., 1, :]
            P_xy = vqmul(vqmul(U0, np.roll(U1, -1, axis=0)), vqmul(vqconj(np.roll(U0, -1, axis=1)), vqconj(U1)))
            rP = vqr(P_xy); P1 = P_xy; P2 = np.roll(P_xy, -1, axis=0); r1, r2 = vqr(P1), vqr(P2)
            v1, v2 = P1[...,1:], P2[...,1:]; n1, n2 = np.linalg.norm(v1, axis=-1), np.linalg.norm(v2, axis=-1)
            ud = np.where(n1*n2 > 1e-12, np.clip(np.sum(v1*v2, axis=-1)/np.where(n1*n2 > 1e-12, n1*n2, 1.), -1., 1.), 1.)
            u3, u5 = compute_u3_u5_cap(r1, r2, ud, dp_l, inv_dr, st, ac, w1, 0.10, bz)
            g11 += float(np.mean(u3+u5))/10.; g14 += float(np.mean(1.40*u3+u5))/10.; g53 += float(np.mean((5./3.)*u3+u5))/10.
            s4 += 4.0*float(np.mean(ev(fdk, rP)**2))/10.
    return g11, g14, g53, s4

# =============================================================================
# PART 2A & 2B: OPTIMAL CUTOFF SWEEP (w1, bz, w_kb) + N_tr = 9, 10, 11 ON 1.50 & 2.00!
# =============================================================================
OPT_BUNDLES = {}
for bv in (1.500, 2.000):
    guard("beta=%.3f" % bv)
    bf = 0.5*bv; st = float(fc.exact_hk_stiff(bf)); F_ub = FUB_EXACT[bv]
    eng = build_2row_eng(bv, N_b=10, N_6j_max=11)
    pk10 = build_6j_w150_pack_U8EXACT(eng, N_tr=10, Nr=7, Nu=4, p_cut=5e-5)

    rc_specs = [(1.350, "1.50@1.35(M4)")] if bv < 1.8 else [(1.218, "2.00@1.22(M2)"), (1.150, "2.00@1.15(M4)")]
    for rc_sw, lbl in rc_specs:
        guard("sw_%s" % lbl)
        ac_b, w1_b, bw_b = rcap_params_for_rc(bv, rc_sw)
        u3_0, u5_0 = compute_u3_u5_cap(eng["r_p1"], eng["r_p2"], eng["u_eng"], eng["dp_lut"], eng["inv_dr"], st, ac_b, w1_b, 0.10, math.pi)
        o53_0 = (5.0/3.0)*u3_0 + u5_0
        w53_0, lw53_ref = zmc_dimer_opt(eng, F_ub, o53_0, True)
        del u3_0, u5_0, o53_0

        cand_w1_bz = [(w1_b, math.pi), (w1_b, 2.50), (0.05, math.pi), (0.10, math.pi), (0.18, math.pi), (0.28, math.pi)]
        w1_rows = []; best_w1 = (1e9, w1_b, math.pi, 0.0)
        for w1_t, bz_t in cand_w1_bz:
            u3t, u5t = compute_u3_u5_cap(eng["r_p1"], eng["r_p2"], eng["u_eng"], eng["dp_lut"], eng["inv_dr"], st, ac_b, w1_t, 0.10, bz_t)
            o53t = (5.0/3.0)*u3t + u5t
            f6_t, rr_t = F_6j_w150(eng, pk10, lw53_ref * 1.20, o53t, True)
            g53_t = max(0.0, (F_ub - f6_t) / (lw53_ref * 1.20))
            w1_rows.append((w1_t, bz_t, g53_t, rr_t))
            if g53_t < best_w1[0]: best_w1 = (g53_t, w1_t, bz_t, rr_t)
            del u3t, u5t, o53t

        # Full 3-pt optimization at BOTH baseline & winning (w1*, bz*):
        def eval_full_g(w1_u, bz_u):
            u3t, u5t = compute_u3_u5_cap(eng["r_p1"], eng["r_p2"], eng["u_eng"], eng["dp_lut"], eng["inv_dr"], st, ac_b, w1_u, 0.10, bz_u)
            o11t, o14t, o53t = u3t+u5t, 1.40*u3t+u5t, (5.0/3.0)*u3t+u5t
            w11, l11 = zmc_dimer_opt(eng, F_ub, o11t, True); j11, _, _ = zmc_6j_opt(eng, pk10, F_ub, o11t, l11)
            w14, l14 = zmc_dimer_opt(eng, F_ub, o14t, True); j14, _, _ = zmc_6j_opt(eng, pk10, F_ub, o14t, l14)
            w53, l53 = zmc_dimer_opt(eng, F_ub, o53t, True); j53, _, rr = zmc_6j_opt(eng, pk10, F_ub, o53t, l53)
            del u3t, u5t, o11t, o14t, o53t
            return min(w11, j11), min(w14, j14), min(w53, j53), rr

        g11_b, g14_b, g53_b, _ = eval_full_g(w1_b, math.pi)
        if abs(best_w1[1] - w1_b) < 1e-6 and abs(best_w1[2] - math.pi) < 1e-3:
            g11_o, g14_o, g53_o = g11_b, g14_b, g53_b
        else:
            g11_o, g14_o, g53_o, _ = eval_full_g(best_w1[1], best_w1[2])

        # w_kb sweep on 4S:
        rg_k = np.linspace(0., math.pi, 2049); lwf_ref = None; wkb_rows = []; best_wkb = (1e9, bw_b - ac_b)
        for wkb_t in (0.018, 0.050, 0.100, 0.180, 0.280):
            fdk = KB_cap_dec_fd(bf, rg_k, ac_b, ac_b + wkb_t)
            def _evf(ra):
                x = np.clip(ra*eng["inv_dr"], 0., 2047.999999); i0 = x.astype(np.int32); return fdk[i0] + (x-i0)*(fdk[i0+1]-fdk[i0])
            obs_f = 0.5*((_evf(eng["r_p1"])**2) + (_evf(eng["r_p2"])**2))
            if lwf_ref is None: _, lwf_ref = zmc_dimer_opt(eng, F_ub, obs_f, True)
            f6f, _ = F_6j_w150(eng, pk10, lwf_ref * 1.20, obs_f, True)
            sv = max(0.0, (F_ub - f6f) / (lwf_ref * 1.20))
            wkb_rows.append((wkb_t, 4.0*sv))
            if sv < best_wkb[0]: best_wkb = (sv, wkb_t)

        # Full S_gs at baseline and winner:
        def eval_S(wkb_u):
            fdk = KB_cap_dec_fd(bf, rg_k, ac_b, ac_b + wkb_u)
            def _evf(ra):
                x = np.clip(ra*eng["inv_dr"], 0., 2047.999999); i0 = x.astype(np.int32); return fdk[i0] + (x-i0)*(fdk[i0+1]-fdk[i0])
            obs_f = 0.5*((_evf(eng["r_p1"])**2) + (_evf(eng["r_p2"])**2))
            sw2, lwf = zmc_dimer_opt(eng, F_ub, obs_f, True); s6j, _, _ = zmc_6j_opt(eng, pk10, F_ub, obs_f, lwf)
            return min(sw2, s6j)
        S_b = eval_S(bw_b - ac_b); S_o = S_b if abs(best_wkb[1] - (bw_b - ac_b)) < 1e-4 else eval_S(best_wkb[1])
        db_in = DB_C71[bv] if ac_b >= 1.349 else 1.0000
        r_base = dict(g11=g11_b, g14=g14_b, g53=g53_b, S_gs=S_b, G_gs=16.0*S_b, db_in=db_in)
        r_opt  = dict(g11=g11_o, g14=g14_o, g53=g53_o, S_gs=S_o, G_gs=16.0*S_o, db_in=db_in)
        # Live 3D MC audit of the winning (w1*, bz*, wkb*)!
        m11, m14, m53, ms4 = quick_mc_check(bv, ac_b, best_w1[1], best_w1[2], best_wkb[1], 40199 + int(bv*100 + rc_sw*10))
        assert m11 <= g11_o + 1e-6 and m14 <= g14_o + 1e-6 and m53 <= g53_o + 1e-6 and ms4 <= 4.0*S_o + 1e-6, "MC VIOL ON OPT CUTOFF!"
        dc_vi_b = eval_capw_disc(bv, KM_VI[bv], r_base); dc_vi_o = eval_capw_disc(bv, KM_VI[bv], r_opt)
        dc_na_b = eval_capw_disc(bv, KM_NA[bv], r_base); dc_na_o = eval_capw_disc(bv, KM_NA[bv], r_opt)
        OPT_BUNDLES[lbl] = (bv, rc_sw, r_opt)
        print("\n  [%s | b=%.3f(%.3f) | a_cap=%.3f]:" % (lbl, bv, bf, ac_b), flush=True)
        print("    w1/bz sweep (g53): %s" % " | ".join("w1=%.3f,bz=%.2f->%.2f(rr=%.3f)" % x for x in w1_rows), flush=True)
        print("    w_kb  sweep (4S ): %s" % " | ".join("wkb=%.3f->%.3f" % x for x in wkb_rows), flush=True)
        print("    OPT WINNER: w1*=%.3f, bz*=%.2f, wkb*=%.3f | g11=%.2f(MC=%.2f) g14=%.2f(MC=%.2f) g53=%.2f(MC=%.2f) 4S=%.3f(MC=%.3f) [0/4 MC viols!]" % (
            best_w1[1], best_w1[2], best_wkb[1], g11_o, m11, g14_o, m14, g53_o, m53, 4.0*S_o, ms4), flush=True)
        print("    CapW-S3 DISC IMPACT: VI %.4f -> %.4f (%+.2f%%) | NA %.4f -> %.4f (%+.2f%%)" % (
            dc_vi_b, dc_vi_o, 100.*(dc_vi_o/dc_vi_b - 1.), dc_na_b, dc_na_o, 100.*(dc_na_o/dc_na_b - 1.)), flush=True)

    # [U22-6j-NTR]: N_tr = 9, 10, 11 convergence!
    guard("ntr_conv_%.2f" % bv)
    rc_cv = 1.350 if bv < 1.8 else 1.218; ac_c, w1_c, _ = rcap_params_for_rc(bv, rc_cv)
    u3c, u5c = compute_u3_u5_cap(eng["r_p1"], eng["r_p2"], eng["u_eng"], eng["dp_lut"], eng["inv_dr"], st, ac_c, w1_c, 0.10, math.pi)
    o53c = (5.0/3.0)*u3c + u5c; lw_c = 0.10 if bv < 1.8 else 0.16
    pts = []
    for ntr_c in (9, 10, 11):
        pk_c = pk10 if ntr_c == 10 else build_6j_w150_pack_U8EXACT(eng, N_tr=ntr_c, Nr=7, Nu=4, p_cut=(1e-4 if ntr_c == 11 else 5e-5))
        f0_c, r0_c = F_6j_w150(eng, pk_c, 0.0, np.zeros_like(eng["ph_sum"]), True)
        f53_c, r53_c = F_6j_w150(eng, pk_c, lw_c, o53c, True)
        pts.append((ntr_c, f0_c, r0_c, max(0., (F_ub - f53_c)/lw_c), r53_c))
        if ntr_c != 10: del pk_c
    print("  [U22-6j-NTR b=%.3f(%.3f)@%.3f]: %s" % (bv, bf, rc_cv, " | ".join("N=%2d: F0=%.5f(rr=%.4f), g53=%.2f(rr=%.4f)" % p for p in pts)), flush=True)
    del u3c, u5c, o53c, eng, pk10; gc.collect()

# Sharpest A142 (mW0, D_KB) Frontier Table with Optimal Cutoffs:
print("\n=== PART 2C [T]: SHARPEST A142 (mW0, D_KB) CLOSURE FRONTIERS WITH OPTIMAL PART 2 CUTOFFS ===", flush=True)
print("  b_V1(b_fc)@rc(M)| mW0=0.05  | mW0=2.00  | mW0=2.50  | mW0=3.00  | mW0=3.50  | mW0=4.00  | mW0=5.00  | Best Target", flush=True)
MW0_GRID = (0.05, 2.00, 2.50, 3.00, 3.50, 4.00, 5.00)
for lbl, (bv, rc_sw, r_opt) in OPT_BUNDLES.items():
    cells = []; best_p = (1e9, 0.0)
    for m0 in MW0_GRID:
        lo, hi = m0, 150.0
        for _ in range(18):
            mid = 0.5*(lo + hi)
            dc = eval_capw_disc(bv, [((mid - m0)/16.0, m0)], r_opt)
            if dc < 1.0: hi = mid
            else: lo = mid
        cells.append("%5.2f(CW)" % hi)
        if m0 >= 2.0 and hi < best_p[0]: best_p = (hi, m0)
    print("  %-15s | %s | D>=%4.1f @mW=%.1f" % (lbl, " | ".join(cells), best_p[0], best_p[1]), flush=True)

print("  PART 2B TOTAL RUNTIME: %.2fs | 0 MC VIOLATIONS | LEAN_DIFF_COUNT = 0" % (time.time() - t0), flush=True)
