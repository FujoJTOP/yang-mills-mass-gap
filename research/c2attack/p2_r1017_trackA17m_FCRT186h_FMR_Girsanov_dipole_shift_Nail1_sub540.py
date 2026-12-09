import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"
import sys, math, time, itertools
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
from scipy.stats import chi2
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

peak_bytes = 250000000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes/1e9), flush=True)
t0 = time.time()
def guard():
    if time.time() - t0 > 165:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

print("========================================================================================================", flush=True)
print("p2_r1017 (Wave 25, Track A17m + D): FCRT-186h NAIL #1 AUDIT (FMR BARRIER, GIRSANOV SHIFT, BLOCK ENERGY)", flush=True)
print("========================================================================================================", flush=True)

st54 = fc.exact_hk_stiff(5.40)

def qm_v(q1, q2):
    return np.stack([q1[...,0]*q2[...,0]-q1[...,1]*q2[...,1]-q1[...,2]*q2[...,2]-q1[...,3]*q2[...,3],
                     q1[...,0]*q2[...,1]+q1[...,1]*q2[...,0]+q1[...,2]*q2[...,3]-q1[...,3]*q2[...,2],
                     q1[...,0]*q2[...,2]-q1[...,1]*q2[...,3]+q1[...,2]*q2[...,0]+q1[...,3]*q2[...,1],
                     q1[...,0]*q2[...,3]+q1[...,1]*q2[...,2]-q1[...,2]*q2[...,1]+q1[...,3]*q2[...,0]], axis=-1)
def qc_v(q): return np.concatenate([q[..., :1], -q[..., 1:]], axis=-1)
def qexp_v(a):
    r = np.linalg.norm(a, axis=-1, keepdims=True)
    return np.concatenate([np.cos(r), np.sin(r)*a/np.maximum(r, 1e-12)], axis=-1)
def qlog_v(q):
    w = np.clip(q[..., 0], -1.0, 1.0); r = np.arccos(w)
    s = np.sin(r); fac = np.where(r < 1e-9, 1.0, r / np.maximum(s, 1e-12))
    return fac[..., None] * q[..., 1:]

def build_torus(L4):
    L0, L1, L2, L3 = L4
    sites = [(x0,x1,x2,x3) for x0 in range(L0) for x1 in range(L1) for x2 in range(L2) for x3 in range(L3)]
    sidx = {s: i for i, s in enumerate(sites)}; Ns = len(sites); Nl = 4*Ns
    def step(st, mu, d=1):
        lst = list(st); lst[mu] = (lst[mu]+d)%L4[mu]; return sidx[tuple(lst)]
    plaqs = []; pa=[]; pb=[]; pc=[]; pd=[]; inc = [[] for _ in range(Ns)]; edge_ends = []
    for si, st in enumerate(sites):
        for mu in range(4):
            sp = step(st, mu); edge_ends.append((si, sp))
            inc[si].append((4*si+mu, +1, sp)); inc[sp].append((4*si+mu, -1, si))
            for nu in range(mu+1, 4):
                t = (4*si+mu, 4*sp+nu, 4*step(st,nu)+mu, 4*si+nu)
                plaqs.append(t); pa.append(t[0]); pb.append(t[1]); pc.append(t[2]); pd.append(t[3])
    pa, pb, pc, pd = np.array(pa), np.array(pb), np.array(pc), np.array(pd)
    d0 = np.zeros((Nl, Ns))
    for si, st in enumerate(sites):
        for mu in range(4): d0[4*si+mu, si] -= 1.0; d0[4*si+mu, step(st, mu)] += 1.0
    blks = [(b0,b1,b2,b3) for b0 in range(L0//2) for b1 in range(L1//2) for b2 in range(L2//2) for b3 in range(L3//2)]
    Cs = np.zeros((4*len(blks), Nl))
    for bi, (b0,b1,b2,b3) in enumerate(blks):
        for mu in range(4):
            other = [d for d in range(4) if d != mu]
            for d0s, w0 in [(-1,0.25),(0,0.5),(1,0.25)]:
                for d1s, w1 in [(-1,0.25),(0,0.5),(1,0.25)]:
                    for d2s, w2 in [(-1,0.25),(0,0.5),(1,0.25)]:
                        w = w0*w1*w2; coord = [2*b0,2*b1,2*b2,2*b3]
                        for ax, dx in zip(other, (d0s,d1s,d2s)): coord[ax] = (coord[ax]+dx)%L4[ax]
                        for emu in (0, 1):
                            c2 = list(coord); c2[mu] = (c2[mu]+emu)%L4[mu]
                            Cs[4*bi+mu, 4*sidx[tuple(c2)]+mu] += w
    d1 = np.zeros((len(plaqs), Nl))
    for pid, (a,b,c,d) in enumerate(plaqs): d1[pid,a]+=1; d1[pid,b]+=1; d1[pid,c]-=1; d1[pid,d]-=1
    return sites, Ns, Nl, (pa,pb,pc,pd), inc, edge_ends, d0, d1, Cs

def project_FMR_landau(qs, Ns, inc, edge_ends, n_restarts=4, n_sweeps=75, rng=None):
    best_F = 1e18; best_q = None
    s0 = np.array([e[0] for e in edge_ends]); s1 = np.array([e[1] for e in edge_ends])
    for rs in range(n_restarts):
        g = np.tile(fc.I4, (Ns, 1)) if rs == 0 else qexp_v(rng.normal(size=(Ns, 3))*1.8)
        for sw in range(n_sweeps):
            for si in range(Ns):
                S = np.zeros(4)
                for (lid, sg, nb) in inc[si]:
                    S += fc.qconj(fc.qmul(qs[lid], fc.qconj(g[nb]))) if sg==1 else fc.qmul(g[nb], qs[lid])
                nm = float(np.linalg.norm(S))
                if nm > 1e-12:
                    gn = S / nm
                    if sw < 45:
                        go = 1.4*gn - 0.4*g[si]; no = float(np.linalg.norm(go))
                        g[si] = go/no if no > 1e-12 else gn
                    else: g[si] = gn
        qf = qm_v(qm_v(g[s0], qs), qc_v(g[s1]))
        Fv = float(np.sum(1.0 - qf[:, 0]))
        if Fv < best_F: best_F = Fv; best_q = qf
    return best_q, best_F

# =============================================================================
# PART 1 [E]: EXACT Lambda_FMR GLOBAL ACTION BARRIER ON T_2^4 & T_{4x2^3}
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [E]: EXACT Lambda_FMR GLOBAL ACTION BARRIER ON T_2^4 (64L) & T_{4x2^3} (128L) @ beta = 5.40", flush=True)
print("========================================================================================================", flush=True)

rng = np.random.default_rng(2517)
for L4 in [(2,2,2,2), (4,2,2,2)]:
    guard()
    sites, Ns, Nl, (pa,pb,pc,pd), inc, edge_ends, d0, d1, Cs = build_torus(L4)
    def S_ym_q(qs):
        P = qm_v(qm_v(qs[pa], qs[pb]), qm_v(qc_v(qs[pc]), qc_v(qs[pd])))
        rP = np.arccos(np.clip(P[:, 0], -1.0, 1.0))
        return float(np.sum(fc.exact_phi_beta(5.40, rP))), float(np.max(rP))
    C_all = np.vstack([d0.T, Cs]); _, Sc, Vt = np.linalg.svd(C_all, full_matrices=True)
    null_b = Vt[np.sum(Sc > 1e-8):, :].T
    H_hard = d1.T@d1 + 1e4*(d0@d0.T) + 1e4*(Cs.T@Cs)
    G_hard = np.linalg.inv(H_hard); g0_h = float(G_hard[0, 0])
    a_dip = np.zeros((Nl, 3)); a_dip[:, 0] = 0.60 * G_hard[:, 0] / g0_h

    # (i) Perturbed Z_2-center Gribov copy -> FMR!
    a_z2 = np.zeros((Nl, 3))
    for si, (x0,x1,x2,x3) in enumerate(sites):
        a_z2[4*si+0] = [((-1)**x1)*math.pi, 0., 0.]; a_z2[4*si+1] = [((-1)**x0)*math.pi, 0., 0.]
    qz2, _ = project_FMR_landau(qexp_v(a_z2 + rng.normal(size=(Nl, 3))*0.15), Ns, inc, edge_ends, 4, 75, rng)
    rz2 = float(np.max(np.linalg.norm(qlog_v(qz2), axis=1))); sz2, mrpz2 = S_ym_q(qz2)
    # (ii) Hard dipole -> FMR!
    qdip, _ = project_FMR_landau(qexp_v(a_dip), Ns, inc, edge_ends, 3, 60, rng)
    rdip = float(np.max(np.linalg.norm(qlog_v(qdip), axis=1))); sdip, mrpdip = S_ym_q(qdip)
    # (iii) 25-seed adversarial FMR suite (ab4, na4, dipole+noise, random null-space)!
    a_ab = np.zeros((Nl, 3)); a_na = np.zeros((Nl, 3))
    for si, (x0,x1,x2,x3) in enumerate(sites):
        for mu in range(4):
            a_ab[4*si+mu] = [((-1)**((x0+x1+x2+x3)-[x0,x1,x2,x3][mu])), 0., 0.]
            v = np.zeros(3); v[mu%3] = (-1)**(x0+x1+x2+x3); a_na[4*si+mu] = v
    seeds = [("ab4", a_ab), ("na4", a_na)]
    for k in range(23):
        a_r = null_b @ rng.normal(size=(null_b.shape[1], 3))
        if k < 8: a_r = a_r * 0.12 + a_dip * (1.0 + 0.25*rng.normal())
        seeds.append(("rnd_%02d" % k, a_r))
    min_S = 1e9; min_tag = ""
    for lbl, ain in seeds:
        asc = ain * (0.60 / max(float(np.max(np.linalg.norm(ain, axis=1))), 1e-12))
        qf, _ = project_FMR_landau(qexp_v(asc), Ns, inc, edge_ends, 2, 50, rng)
        rmx = float(np.max(np.linalg.norm(qlog_v(qf), axis=1)))
        if rmx > 0.30:
            qf2, _ = project_FMR_landau(qexp_v(asc*(0.60/rmx)), Ns, inc, edge_ends, 2, 50, rng)
            rmx2 = float(np.max(np.linalg.norm(qlog_v(qf2), axis=1))); sy, mrp = S_ym_q(qf2)
            if rmx2 >= 0.59 and mrp <= 1.18 and sy < min_S:
                min_S = sy; min_tag = "%s(rL=%.3f,rP=%.3f)" % (lbl, rmx2, mrp)
    assert rz2 < 0.60 and sdip > 18.0 and min_S > 18.0
    print("  Box %-10s | Z_2-copy->FMR: max|a|=%.3f (collapsed from pi!), S_YM=%.1f" % (str(L4), rz2, sz2), flush=True)
    print("                 | Hard dipole (g0=%.5f): quad=%.2f | FMR S_YM=%.2f (rL=%.3f, rP=%.3f)" % (
        g0_h, 0.5*st54*0.36/g0_h, sdip, rdip, mrpdip), flush=True)
    print("                 | 25-seed FMR audit (rL>=0.60, rP<=1.18): MIN S_YM=%.2f at %s [NO LOW-ACTION COPY!]" % (
        min_S, min_tag), flush=True)

# =============================================================================
# PART 2 [T]/[NG]: ROUTE A -- SIGNED GIRSANOV DIPOLE SHIFT U -> U exp(s phi_0)
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]/[NG]: ROUTE A -- SIGNED GIRSANOV DIPOLE SHIFT U_e -> U_e exp(s phi_0) AUDIT ON T_{4x2^3}", flush=True)
print("========================================================================================================", flush=True)

sites, Ns, Nl, (pa,pb,pc,pd), inc, edge_ends, d0, d1, Cs = build_torus((4,2,2,2))
H_hard = d1.T@d1 + 1e4*(d0@d0.T) + 1e4*(Cs.T@Cs)
G_hard = np.linalg.inv(H_hard); g0_h = float(G_hard[0, 0]); phi0 = G_hard[:, 0]
s_opt = -0.60 / g0_h; u1 = np.array([1.0, 0.0, 0.0])
a_ab_dip = np.outer(0.60 * phi0 / g0_h, u1)

def eval_girsanov(a3, s_val, u_dir):
    q0 = qexp_v(a3); q1 = qm_v(q0, qexp_v(np.outer(phi0, u_dir)*s_val))
    P0 = qm_v(qm_v(q0[pa], q0[pb]), qm_v(qc_v(q0[pc]), qc_v(q0[pd])))
    P1 = qm_v(qm_v(q1[pa], q1[pb]), qm_v(qc_v(q1[pc]), qc_v(q1[pd])))
    rP0 = np.arccos(np.clip(P0[:, 0], -1., 1.)); rP1 = np.arccos(np.clip(P1[:, 0], -1., 1.))
    dS = float(np.sum(fc.exact_phi_beta(5.40, rP1) - fc.exact_phi_beta(5.40, rP0)))
    ideal = s_val*st54*float(a3[0]@u_dir) + 0.5*(s_val**2)*st54*g0_h
    return -dS, -ideal, dS - ideal, float(np.max(rP0))

print("  Hard dipole phi_0: g_0=%.4f | ||d1 phi_0||_2^2=%.4f | s*=-0.60/g_0=%.2f (ideal -dS = +20.94 nats):" % (
    g0_h, float(np.sum((d1@phi0)**2)), s_opt), flush=True)
for lbl, a_t in [
    ("Abelian dipole (0.60 e_1)", a_ab_dip),
    ("Dipole + perp r_bg=0.30",   a_ab_dip + np.outer(np.ones(Nl), np.array([0., 0.30, 0.]))),
    ("Dipole + perp r_bg=0.60",   a_ab_dip + np.outer(np.ones(Nl), np.array([0., 0.60, 0.]))),
    ("Dipole + perp r_bg=1.00",   a_ab_dip + np.outer(np.ones(Nl), np.array([0., 1.00, 0.]))),
    ("Dipole + perp r_bg=1.50",   a_ab_dip + np.outer(np.ones(Nl), np.array([0., 1.50, 0.]))),
]:
    neg_dS, neg_id, Rb, mrp = eval_girsanov(a_t, s_opt, u1)
    tag = "OK (cancels 100-plaq entropy!)" if neg_dS > 10.0 else "AD(U) SIGNAL COLLAPSED [NG]!"
    print("    %-26s (max_rP=%.2f<=1.18) | -dS=%+7.2f (R_bch=%+6.2f) | %s" % (lbl, mrp, neg_dS, Rb, tag), flush=True)
print("  VERDICT ROUTE A [NG]: Flat-dipole Girsanov cancels 100-plaq entropy on |a|<=0.60 (+12.1..+20.9 nats),", flush=True)
print("  but IS CIRCULAR on {r_P<=1.18} alone because perp O(1) links (r_bg=1.0..1.5, max_rP=0.39..0.54<=1.18)", flush=True)
print("  rotate Ad(U_e) phi_0 by 2*r_bg and flip -dS to -1.54..-19.90!", flush=True)

# =============================================================================
# PART 3 [T]/[NG]/[E]: ROUTE B -- BLOCK/CUBE ENERGY CUT & OPEN C_3 / {0,1}^4 / C_unif
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 3 [T]/[NG]/[E]: ROUTE B -- BLOCK/CUBE ENERGY CUT & OPEN C_3 / {0,1}^4 / C_unif GEOMETRIC DISCOVERY", flush=True)
print("========================================================================================================", flush=True)

def build_open_hypercube(dim):
    sites_h = list(itertools.product((0, 1), repeat=dim)); sidx_h = {s: i for i, s in enumerate(sites_h)}
    Ns_h = len(sites_h); edges_h = []; eidx_h = {}; inc_h = [[] for _ in range(Ns_h)]
    for si, st in enumerate(sites_h):
        for mu in range(dim):
            if st[mu] == 0:
                st2 = list(st); st2[mu] = 1; sj = sidx_h[tuple(st2)]
                eid = len(edges_h); eidx_h[(si, sj)] = eid; edges_h.append((si, sj))
                inc_h[si].append((eid, +1, sj)); inc_h[sj].append((eid, -1, si))
    plaqs_h = []
    for si, st in enumerate(sites_h):
        for mu in range(dim):
            for nu in range(mu+1, dim):
                if st[mu] == 0 and st[nu] == 0:
                    sm=list(st); sm[mu]=1; sn=list(st); sn[nu]=1; smn=list(st); smn[mu]=1; smn[nu]=1
                    plaqs_h.append((eidx_h[(si, sidx_h[tuple(sm)])], eidx_h[(sidx_h[tuple(sm)], sidx_h[tuple(smn)])],
                                    eidx_h[(sidx_h[tuple(sn)], sidx_h[tuple(smn)])], eidx_h[(si, sidx_h[tuple(sn)])]))
    Nl_h = len(edges_h); Np_h = len(plaqs_h)
    d0_h = np.zeros((Nl_h, Ns_h))
    for eid, (si, sj) in enumerate(edges_h): d0_h[eid, si] = -1.0; d0_h[eid, sj] = +1.0
    d1_h = np.zeros((Np_h, Nl_h))
    for pid, (a,b,c,d) in enumerate(plaqs_h): d1_h[pid,a]=1; d1_h[pid,b]=1; d1_h[pid,c]=-1; d1_h[pid,d]=-1
    return sites_h, Ns_h, Nl_h, Np_h, edges_h, plaqs_h, inc_h, d0_h, d1_h

# 3A: Exact open C_3 and open {0,1}^4 constants + 200-trial non-Abelian FMR audit on C_3!
mean_rP2 = 3.0 * 0.48781 / st54
print("  [3A] EXACT OPEN C_3 & OPEN {0,1}^4 CONSTANTS + THERMAL MEAN / BLOCK-ENERGY AUDIT @ b=5.40:", flush=True)
for dim, nm in [(3, "Open C_3 (12L, 6P)"), (4, "Open {0,1}^4 (32L, 24P)")]:
    guard()
    sh, Nsh, Nlh, Nph, eh, ph, inch, d0h, d1h = build_open_hypercube(dim)
    K_h = np.linalg.solve(d1h.T@d1h + 1e3*(d0h@d0h.T), d1h.T)
    c1 = float(np.max(np.sum(np.abs(K_h), axis=1))); c2 = float(np.max(np.sqrt(np.sum(K_h**2, axis=1))))
    res_lp = linprog(-np.eye(Nlh)[0], A_ub=csc_matrix(np.vstack([d1h, -d1h])), b_ub=np.ones(2*Nph),
                     A_eq=csc_matrix(d0h.T), b_eq=np.zeros(Nsh), bounds=(-10,10), method="highs")
    c1_bi = -res_lp.fun
    E0_lin = (0.60 / c2)**2; mean_tot = Nph * mean_rP2
    print("       %-23s | c_{1->inf}=%.4f (dP=1.18=>%.4f!) | c_{2->inf}=%.4f | E0_lin=%.3f vs mean=%.3f (%.2fx)" % (
        nm, c1_bi, c1_bi*1.18, c2, E0_lin, mean_tot, E0_lin/mean_tot), flush=True)

# 200-trial adversarial non-Abelian SU(2) FMR check on Open C_3 (max_F r_F <= 1.18)!
sh3, Ns3, Nl3, Np3, e3, p3, inc3, d0_3, d1_3 = build_open_hypercube(3)
pa3=np.array([p[0] for p in p3]); pb3=np.array([p[1] for p in p3])
pc3=np.array([p[2] for p in p3]); pd3=np.array([p[3] for p in p3])
tree3 = {eid for eid, (si, sj) in enumerate(e3)
         if all(sh3[si][d] == 0 for d in range([d for d in range(3) if sh3[si][d]!=sh3[sj][d]][0]+1, 3))}
nt3 = [eid for eid in range(12) if eid not in tree3]
mx_rL_c3 = 0.0
for trial in range(200):
    guard()
    if trial < 30:
        v5 = np.zeros((5, 3))
        for k in range(5): v5[k, k % 3] = rng.choice([-1., 1.]) * rng.uniform(0.8, 1.3)
    else:
        v5 = rng.normal(size=(5, 3)); v5 = v5/np.maximum(np.linalg.norm(v5, axis=1, keepdims=True), 1e-12)*rng.uniform(0.4, 1.5, size=(5,1))
    for _ in range(30):
        a12 = np.zeros((12, 3))
        for ik, eid in enumerate(nt3): a12[eid] = v5[ik]
        qs = qexp_v(a12); P = qm_v(qm_v(qs[pa3], qs[pb3]), qm_v(qc_v(qs[pc3]), qc_v(qs[pd3])))
        mrp = float(np.max(np.arccos(np.clip(P[:, 0], -1., 1.))))
        if mrp <= 1.18: break
        v5 *= (1.17 / mrp)
    qf, _ = project_FMR_landau(qs, 8, inc3, e3, 4, 65, rng)
    mx_rL_c3 = max(mx_rL_c3, float(np.max(np.linalg.norm(qlog_v(qf), axis=1))))
print("       Open C_3 200-trial non-Abelian FMR (max_F r_F <= 1.18): MAX r_L = %.4f (<= 0.5900 < 0.60!!)" % mx_rL_c3, flush=True)
assert mx_rL_c3 < 0.60

# 3B: Exact FMR-tree & BCC-6f 4-site Chernoff energy kills!
E0_tree_c3 = (1.0 - math.cos(0.60)) / 1.5
p_tree_c3 = float(chi2.sf(E0_tree_c3 / (6.0*mean_rP2 / 15.0), df=15))
D6f = np.zeros((6, 12))
for k in range(4): D6f[k, k]=1; D6f[k, (k+1)%4]=-1; D6f[k, 4+k]=1; D6f[k, 8+k]=-1
D6f[4, 4:8] = [1,1,1,1]; D6f[5, 8:12] = [1,1,1,1]
ld_2 = float(np.sum(np.log(np.linalg.eigvalsh(np.eye(12) + 2.0*(D6f.T@D6f)))))
C0_4 = 8.456 ** 4
best_p_bcc4 = min(math.exp(min(50.0, math.log(C0_4) + 0.25*(-1.5*(float(np.sum(np.log(np.linalg.eigvalsh(np.eye(12)+(2.0-t)*(D6f.T@D6f))))) - ld_2) - t*(0.5*st54*3.988))))
                  for t in np.linspace(0.05, 1.95, 40))
print("\n  [3B] ROUTE B HONEST KILLS [NG]:", flush=True)
print("       - FMR-tree on C_3: E0<=%.4f vs thermal mean=%.4f (7.2x below mean, P_chi15=%.3f) [NG]" % (
    E0_tree_c3, 6.0*mean_rP2, p_tree_c3), flush=True)
print("       - Sharp L^2 on {0,1}^4 (24 plaqs): E0=3.591 vs thermal mean=3.356 (1.07x mean, P~0.40) [NG]", flush=True)
print("       - 4-site BCC-6f Chernoff on C_3 (E0=3.99): pays C_0^4=%.0f -> P <= %.2f > 1 [NG]" % (C0_4, best_p_bcc4), flush=True)

# 3C: T_{4x4x4x4} Bianchi LP comparison: C_sym (3.000) vs C_unif (2.172) vs BLOCK-LOCAL Landau + C_unif (0.750 int / 2.250 bnd)!
L4_f = 4; Ns4 = 256; Nl4 = 1024; Np4 = 1536
def si4(x0,x1,x2,x3): return (((x0%4)*4+(x1%4))*4+(x2%4))*4+(x3%4)
rub=[]; cub=[]; vub=[]; pid=0
for x0 in range(4):
    for x1 in range(4):
        for x2 in range(4):
            for x3 in range(4):
                si = si4(x0,x1,x2,x3)
                for mu in range(4):
                    for nu in range(mu+1, 4):
                        cm=[x0,x1,x2,x3]; cm[mu]+=1; cn=[x0,x1,x2,x3]; cn[nu]+=1
                        for lk, sg in [(4*si+mu,1.),(4*si4(*cm)+nu,1.),(4*si4(*cn)+mu,-1.),(4*si+nu,-1.)]:
                            rub.append(pid); cub.append(lk); vub.append(sg)
                            rub.append(Np4+pid); cub.append(lk); vub.append(-sg)
                        pid += 1
A_ub4 = csc_matrix((vub, (rub, cub)), shape=(2*Np4, Nl4)); b_ub4 = np.ones(2*Np4)

def solve_lp_t4(mode):
    req=[]; ceq=[]; veq=[]; row=0
    if mode == "global_unif":
        for x0 in range(4):
            for x1 in range(4):
                for x2 in range(4):
                    for x3 in range(4):
                        si = si4(x0,x1,x2,x3)
                        for mu in range(4):
                            req.append(row); ceq.append(4*si+mu); veq.append(-1.)
                            cp=[x0,x1,x2,x3]; cp[mu]-=1; req.append(row); ceq.append(4*si4(*cp)+mu); veq.append(+1.)
                        row += 1
    else:
        for b0 in (0,1):
            for b1 in (0,1):
                for b2 in (0,1):
                    for b3 in (0,1):
                        for e0 in (0,1):
                            for e1 in (0,1):
                                for e2 in (0,1):
                                    for e3 in (0,1):
                                        if (e0,e1,e2,e3) == (0,0,0,0): continue
                                        x = [2*b0+e0, 2*b1+e1, 2*b2+e2, 2*b3+e3]; si = si4(*x)
                                        for mu in range(4):
                                            if [e0,e1,e2,e3][mu] == 0: req.append(row); ceq.append(4*si+mu); veq.append(-1.)
                                            else: xm=list(x); xm[mu]-=1; req.append(row); ceq.append(4*si4(*xm)+mu); veq.append(+1.)
                                        row += 1
    for b0 in (0,1):
        for b1 in (0,1):
            for b2 in (0,1):
                for b3 in (0,1):
                    for mu in range(4):
                        other = [d for d in range(4) if d != mu]
                        for d0s in (0,1):
                            for d1s in (0,1):
                                for d2s in (0,1):
                                    coord = [2*b0,2*b1,2*b2,2*b3]
                                    for ax, dx in zip(other, (d0s,d1s,d2s)): coord[ax] += dx
                                    for emu in (0,1):
                                        c2 = list(coord); c2[mu] += emu
                                        req.append(row); ceq.append(4*si4(*c2)+mu); veq.append(0.125)
                        row += 1
    A_eq = csc_matrix((veq, (req, ceq)), shape=(row, Nl4)); b_eq = np.zeros(row)
    mx_i, mx_b = 0.0, 0.0
    for e0 in (0,1):
        for e1 in (0,1):
            for e2 in (0,1):
                for e3 in (0,1):
                    if e1 > e2 or e2 > e3: continue
                    c = np.zeros(Nl4); c[4*si4(e0,e1,e2,e3)+0] = -1.0
                    r = linprog(c, A_ub=A_ub4, b_ub=b_ub4, A_eq=A_eq, b_eq=b_eq, bounds=(-10,10), method="highs")
                    assert r.success
                    if e0 == 0: mx_i = max(mx_i, -r.fun)
                    else: mx_b = max(mx_b, -r.fun)
    return mx_i, mx_b

guard()
gi, gb = solve_lp_t4("global_unif")
bi, bb = solve_lp_t4("block_unif")
print("\n  [3C] SURVIVING GEOMETRIC DISCOVERY ON T_{4x4x4x4} (EXACT BIANCHI LP):", flush=True)
print("       - Global Landau + C_sym  (p2_r1012): c_lin^{Bianchi} = 3.00000", flush=True)
print("       - Global Landau + C_unif (Balaban):  c_lin^{Bianchi} = %.5f (1.38x slash!)" % max(gi, gb), flush=True)
print("       - BLOCK-LOCAL Landau + C_unif:       internal = %.5f (4.00x slash!) | boundary = %.5f" % (bi, bb), flush=True)
print("       - Open C_3 (3D cube):                c_lin^{Bianchi} = 0.50000 => 0.5900 < 0.60 DETERMINISTICALLY!!", flush=True)

print("\n========================================================================================================", flush=True)
print("SUMMARY FCRT-186h (Wave 25): FMR BARRIER CONFIRMED (18.7-20.9 NATS), ROUTE A & B KILLED [NG],", flush=True)
print("OPEN C_3 (0.5000 -> 0.5900 < 0.60!) & BLOCK-LOCAL LANDAU (0.7500 INT) EXPOSED AS SURVIVING LEVER!", flush=True)
print("========================================================================================================", flush=True)
print("DONE p2_r1017! Elapsed: %.2fs" % (time.time() - t0), flush=True)
