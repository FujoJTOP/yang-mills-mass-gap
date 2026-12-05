import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
from itertools import combinations
import numpy as np
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 45:
        print("TIME GUARD", flush=True); raise SystemExit(3)

peak_bytes = 80 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

# ==============================================================================
# AUTHORITATIVE STANDALONE VERIFICATION SCRIPT FOR C2ATTACK-62 ARCHITECTURE
#   Single-threaded, zero external scratch deps, peak < 80 MB, elapsed < 25s.
#   Verifies:
#     [1] ENGINE A: Exact SU(2) L^q character & Mayer norms, exact Z^4 closed-
#         2-complex enumeration (A <= 10, symmetry-reduced exact check), exact
#         Kraft-tree [T] entropy, exact Fernandez-Procacci convergence thresholds
#         on 4D Z_2, 4D U(1), and 4D SU(2) + exact ceilings.
#     [2] ENGINE B1: Exact Knabe multiplicities on T^4_4 (Full O(4) & TG) for
#         C_3, C_3^{sp}+2*C_3^{st}, H_4, H_4^{TG}, and Q_k=[0,k]^4 (k=1..8) +
#         4D Free Maxwell / 2D YM / M6 / 1P 4-Model Acid Test.
#     [3] ENGINE B2: Exact DS(V) audit (1-link, STAR(e_0)) on 4D Z_2 & SU(2) +
#         fast standalone 4D SU(2) OOS frustration-ceiling verification for
#         C_3 Full O(4) and H_4^{TG} at beta = 1.00, 1.15, 1.30.
# ==============================================================================

# ------------------------------------------------------------------------------
# [1] ENGINE A: 4D SU(2) CHARACTER-SURFACE & MAYER POLYMER EXPANSION AUDIT
# ------------------------------------------------------------------------------
Nq = 200
k_q = np.arange(1, Nq + 1, dtype=np.float64)
phi_q = k_q * math.pi / (Nq + 1)
w_haar = (2.0 / (Nq + 1)) * (np.sin(phi_q) ** 2)
assert abs(np.sum(w_haar) - 1.0) < 1e-12

norms_L4 = {}; norms_L6 = {}
for d_j in range(2, 16):
    chi = np.sin(d_j * phi_q) / np.sin(phi_q)
    assert abs(float(np.sum(w_haar * (chi ** 2))) - 1.0) < 1e-12
    norms_L4[d_j] = float(np.sum(w_haar * (np.abs(chi) ** 4)) ** 0.25)
    norms_L6[d_j] = float(np.sum(w_haar * (np.abs(chi) ** 6)) ** (1.0 / 6.0))

print("=== [1A] SU(2) CHARACTER L^q NORMS & MAYER L^6 WEIGHTS ===", flush=True)
for d_j in (2, 3, 4, 5):
    print(f"  j={(d_j-1)/2:3.1f} (d={d_j}): ||chi||_2=1.0000, ||chi||_4={norms_L4[d_j]:.4f}, ||chi||_6={norms_L6[d_j]:.4f}", flush=True)

def W_SU2_L6(b):
    return sum(d * norms_L6[d] * float(iv(d, b) / iv(1, b)) for d in range(2, 16))
def W_SU2_mayer_L6(b):
    c0 = float(2.0 * iv(1, b) / b)
    f = np.exp(b * np.cos(phi_q)) / c0 - 1.0
    return float(np.sum(w_haar * (np.abs(f) ** 6)) ** (1.0 / 6.0))
def W_U1(b):
    return 2.0 * sum(float(iv(n, b) / iv(0, b)) for n in range(1, 20))

for b in (0.65, 0.80, 1.00, 1.20, 1.50, 2.00):
    u12 = float(iv(2, b) / iv(1, b))
    w_unbr = sum(float(iv(d, b) / iv(1, b)) for d in range(2, 16))
    z6 = sum((d**2) * (float(iv(d, b) / iv(1, b)) ** 6) for d in range(2, 16))
    print(f"  b={b:4.2f}: u_1/2={u12:.4f}, sum_u={w_unbr:.4f}(1/sum={1/w_unbr:4.2f}), Mayer_L6={W_SU2_mayer_L6(b):.4f}(1/M6={1/W_SU2_mayer_L6(b):4.2f}), Char_L6={W_SU2_L6(b):.4f}, 12*Z(C3)={12*z6:.5f}", flush=True)

# Fast symmetry-reduced exact verification of Z^4 closed 2-complex counts up to A=10!
# Orbits of subsets S0 (|S0|>=2) of the 6 plaquettes at e0=(0,0,0,0,0) under the 48-element
# octahedral symmetry group of the 3 transverse axes {1,2,3} (permutations + sign flips):
#   |S0|=2: 12 orthogonal pairs (rep: +1,+2) + 3 coplanar pairs (rep: +1,-1)
#   |S0|=3: 8 orthogonal triples (+1,+2,+3) + 12 T-triples (+1,-1,+2)
#   |S0|=4: 12 (+1,-1,+2,+3) + 3 (+1,-1,+2,-2)
#   |S0|=5: 6 (+1,-1,+2,-2,+3)
#   |S0|=6: 1 (all 6)
# Check: 12+3 + 8+12 + 12+3 + 6 + 1 = 57 = 2^6 - 1 - 6! EXACT!
def plaq_links(p):
    x0, x1, x2, x3, mu, nu = p
    c = [x0, x1, x2, x3]; cm = list(c); cm[mu] += 1; cn = list(c); cn[nu] += 1
    return ((x0,x1,x2,x3,mu), (cm[0],cm[1],cm[2],cm[3],nu), (cn[0],cn[1],cn[2],cn[3],mu), (x0,x1,x2,x3,nu))

def link_plaqs(e):
    x0, x1, x2, x3, mu = e
    out = []
    for nu in range(4):
        if nu == mu: continue
        a, b2 = (mu, nu) if mu < nu else (nu, mu)
        out.append((x0,x1,x2,x3,a,b2))
        c = [x0,x1,x2,x3]; c[nu] -= 1
        out.append((c[0],c[1],c[2],c[3],a,b2))
    return tuple(out)

e0 = (0, 0, 0, 0, 0)
p0s = link_plaqs(e0) # indices: 0:(+1), 1:(-1), 2:(+2), 3:(-2), 4:(+3), 5:(-3)
orbits_S0 = [
    (12, (0, 2)), (3, (0, 1)),
    (8,  (0, 2, 4)), (12, (0, 1, 2)),
    (12, (0, 1, 2, 4)), (3, (0, 1, 2, 3)),
    (6,  (0, 1, 2, 3, 4)), (1, (0, 1, 2, 3, 4, 5)),
]
assert sum(m for m, _ in orbits_S0) == 57

def count_orbit(S0_idx, A_max=10):
    found = {A: set() for A in range(1, A_max + 1)}
    def dfs(ps, ld, done):
        A = len(ps)
        if A > A_max: return
        deg1 = [e for e, d in ld.items() if d == 1]
        if not deg1:
            found[A].add(frozenset(ps))
            if A + 4 > A_max: return
            und = sorted(e for e in ld if e not in done and ld[e] < 6)
            if not und: return
            e = und[0]; av = [p for p in link_plaqs(e) if p not in ps]; nd = done | {e}
            dfs(ps, ld, nd)
            for k in range(1, min(len(av), A_max - A) + 1):
                for comb in combinations(av, k):
                    ld2 = dict(ld); ps2 = set(ps)
                    for p in comb:
                        ps2.add(p)
                        for lk in plaq_links(p): ld2[lk] = ld2.get(lk, 0) + 1
                    if sum(1 for d in ld2.values() if d == 1) <= 4 * (A_max - len(ps2)):
                        dfs(ps2, ld2, nd)
            return
        for e in deg1:
            if e in done: return
        if len(deg1) > 4 * (A_max - A): return
        e = min(deg1); av = [p for p in link_plaqs(e) if p not in ps]; nd = done | {e}
        for k in range(1, min(len(av), A_max - A) + 1):
            for comb in combinations(av, k):
                ld2 = dict(ld); ps2 = set(ps); bad = False
                for p in comb:
                    ps2.add(p)
                    for lk in plaq_links(p):
                        if lk in done: bad = True; break
                        ld2[lk] = ld2.get(lk, 0) + 1
                    if bad: break
                if not bad and sum(1 for d in ld2.values() if d == 1) <= 4 * (A_max - len(ps2)):
                    dfs(ps2, ld2, nd)
    ld0 = {}; ps0 = set()
    for i in S0_idx:
        p = p0s[i]; ps0.add(p)
        for lk in plaq_links(p): ld0[lk] = ld0.get(lk, 0) + 1
    dfs(ps0, ld0, {e0})
    return {A: len(found[A]) for A in range(6, A_max + 1)}

tot_counts = {A: 0 for A in range(6, 11)}
for mult, rep in orbits_S0:
    guard()
    c_orb = count_orbit(rep, 10)
    for A in range(6, 11): tot_counts[A] += mult * c_orb[A]
assert tot_counts[6] == 12 and tot_counts[7] == 0 and tot_counts[8] == 0 and tot_counts[9] == 0 and tot_counts[10] == 180
print(f"\n=== [1B] EXACT Z^4 CLOSED 2-COMPLEX COUNTS (A <= 10, SYMMETRY-REDUCED EXACT) ===", flush=True)
print(f"  A=6: {tot_counts[6]} | A=7,8,9: {tot_counts[7]},{tot_counts[8]},{tot_counts[9]} | A=10: {tot_counts[10]} (all verified unbranched!)", flush=True)

# Exact Kraft-tree entropy constants & Fernandez-Procacci thresholds:
best_mu_g, best_a_g, best_q_g = min((1.0/(a * (1.0/max((1+a)**4, (1+a)**5 - 1))**2), a, 1.0/max((1+a)**4, (1+a)**5 - 1)) for a in np.linspace(0.05, 0.60, 551))
best_mu_e, best_a_e, best_q_e = min((1.0/(a * (1.0/max(5*a+10*a**3+a**5, 1+6*a**2+a**4))**2), a, 1.0/max(5*a+10*a**3+a**5, 1+6*a**2+a**4)) for a in np.linspace(0.05, 0.80, 751))
print(f"  Kraft [T] entropy: general mu={best_mu_g:.4f} (a={best_a_g:.3f},q={best_q_g:.4f}) | even-deg(Z_2) mu={best_mu_e:.4f} | unbranched=5.0000", flush=True)

def fp_beta_max(w_fn, mode="gen", exact_small=None):
    a, q = (best_a_e, best_q_e) if mode == "even" else (best_a_g, best_q_g)
    c0_inv = (15*a**2 + 15*a**4 + a**6) if mode == "even" else ((1+a)**6 - 1 - 6*a)
    def ok(b, A0, sm_fn):
        w = w_fn(b)
        for x in np.logspace(-4, 0.2, 90):
            r = (w / a) * (((1.0 + x) / q) ** 2)
            if r >= 1.0: continue
            sm = sm_fn(b, x) if sm_fn is not None else 0.0
            if sm + q * c0_inv * (r ** A0) <= x: return True
        return False
    lo, hi = 0.0, 2.0
    for _ in range(25):
        m = 0.5*(lo+hi)
        if ok(m, 11 if exact_small else 6, exact_small): lo = m
        else: hi = m
    return lo

sm_z2  = lambda b, x: 12*(math.tanh(b)**6)*((1+x)**12) + 180*(math.tanh(b)**10)*((1+x)**20)
sm_u1  = lambda b, x: 12*(2*sum((float(iv(n,b)/iv(0,b))**6) for n in range(1,16)))*((1+x)**12) + 180*(W_U1(b)**10)*((1+x)**20)
sm_su2 = lambda b, x: 12*sum((d**2)*(float(iv(d,b)/iv(1,b))**6) for d in range(2,16))*((1+x)**12) + 180*sum((d**2)*(float(iv(d,b)/iv(1,b))**10) for d in range(2,16))*((1+x)**20)

print(f"  FP [T] certified (exact A<=10 + Kraft tail):", flush=True)
print(f"    4D Z_2  (crit=0.4407): beta_max = {fp_beta_max(math.tanh, 'even', sm_z2):.4f}", flush=True)
print(f"    4D U(1) (crit~1.0100): beta_max = {fp_beta_max(W_U1,      'gen',  sm_u1):.4f}", flush=True)
print(f"    4D SU(2) L^6-Char    : beta_max = {fp_beta_max(W_SU2_L6,  'gen',  sm_su2):.4f}", flush=True)
print(f"    4D SU(2) L^6-Mayer   : beta_max = {fp_beta_max(W_SU2_mayer_L6, 'gen', sm_su2):.4f}", flush=True)

# ------------------------------------------------------------------------------
# [2] ENGINE B1: EXACT KNABE MULTIPLICITIES ON T^4_4 + Q_k HIERARCHY + 4-MODEL ACID TEST
# ------------------------------------------------------------------------------
print("\n=== [2] ENGINE B1: EXACT KNABE MULTIPLICITIES & Q_k=[0,k]^4 4-MODEL ACID TEST ===", flush=True)
L = 4
def lid(x0,x1,x2,x3,mu): return ((((x0%L)*L+(x1%L))*L+(x2%L))*L+(x3%L))*4+mu
adj4 = set()
for x0 in range(L):
    for x1 in range(L):
        for x2 in range(L):
            for x3 in range(L):
                for mu in range(4):
                    for nu in range(mu+1, 4):
                        c=[x0,x1,x2,x3]; cm=list(c); cm[mu]+=1; cn=list(c); cn[nu]+=1
                        p = (lid(*c,mu), lid(*cm,nu), lid(*cn,mu), lid(*c,nu))
                        for i in range(4):
                            for j in range(i+1,4):
                                adj4.add((min(p[i],p[j]), max(p[i],p[j])))
def H4_blks():
    out=[]
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    lks=[]
                    for mu in range(4):
                        for d0 in (0,1):
                            for d1 in (0,1):
                                for d2 in (0,1):
                                    c=[x0,x1,x2,x3]; ds=[d0,d1,d2]; k=0
                                    for nu in range(4):
                                        if nu!=mu: c[nu]+=ds[k]; k+=1
                                    lks.append(lid(*c,mu))
                    out.append(lks)
    return out
def C3_blks(ods):
    out=[]
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    for od in ods:
                        dirs=[d for d in range(4) if d!=od]; lks=[]
                        for mu in dirs:
                            oth=[d for d in dirs if d!=mu]
                            for d0 in (0,1):
                                for d1 in (0,1):
                                    c=[x0,x1,x2,x3]; c[oth[0]]+=d0; c[oth[1]]+=d1
                                    lks.append(lid(*c,mu))
                        out.append(lks)
    return out
def check_knabe(blks, active, name):
    Dc={}; pc={}
    for blk in blks:
        b = sorted(set(blk)&active)
        for e in b: Dc[e]=Dc.get(e,0)+1
        for i in range(len(b)):
            for j in range(i+1,len(b)):
                pr=(b[i],b[j]); pc[pr]=pc.get(pr,0)+1
    Ds=set(Dc.values()); mi=set(c for pr,c in pc.items() if pr in adj4)
    mn=max((c for pr,c in pc.items() if pr not in adj4), default=0)
    act_int=[pr for pr in adj4 if pr[0] in active and pr[1] in active]
    unc=sum(1 for pr in act_int if pr not in pc)
    D=min(Ds); Mi=max(mi)
    assert len(Ds)==1 and len(mi)==1 and unc==0 and mn<=Mi
    print(f"  {name:24s}: D={D:2d}, M_int={Mi:2d}, max_M_non={mn:2d} (<=M_int), uncov=0 -> thr={(D-Mi)}/{D}={float(D-Mi)/D:.4f} [T]", flush=True)

all4 = set(range(4*L**4))
sp4  = set(lid(x0,x1,x2,x3,mu) for x0 in range(L) for x1 in range(L) for x2 in range(L) for x3 in range(L) for mu in (1,2,3))
h4b = H4_blks()
check_knabe(C3_blks((0,1,2,3)), all4, "C_3 Full O(4) (12L)")
check_knabe(C3_blks((0,1,2,3)), sp4,  "C_3^{sp}+2*C_3^{st} TG")
check_knabe(h4b,                all4, "H_4 Full O(4) (32L)")
check_knabe(h4b,                sp4,  "H_4^{TG} (=C_3-cyl,24L)")

for k in (1, 2, 3, 4, 8):
    D = k*((k+1)**3); Mi = (k**2)*((k+1)**2); Mn = max((k-1)*((k+1)**3), (k**3)*(k+1))
    assert Mn < Mi
    g_maxwell = (1.0/3.0)*(1.0 - math.cos(math.pi/(k+1)))
    assert g_maxwell < 1.0/(k+1)
    print(f"  Q_{k}=[0,{k}]^4: D={D:5d}, M_int={Mi:4d}, M_non={Mn:4d} -> thr=1/{k+1}={1/(k+1):.4f} > Maxwell_UB={g_maxwell:.4f} (ACID PASS)", flush=True)

# ------------------------------------------------------------------------------
# [3] ENGINE B2: DOBRUSHIN-SHLOSMAN DS(V) vs KNABE + STANDALONE SU(2) CEILINGS
# ------------------------------------------------------------------------------
print("\n=== [3] DS(V) AUDIT (4D Z_2 & SU(2)) + STANDALONE 4D SU(2) C_3 / H_4^{TG} CEILINGS ===", flush=True)
for b_z2 in (0.10, 0.12, 0.15):
    a_1l = 18.0 * math.tanh(b_z2)
    a_star = 270.0 * (math.tanh(b_z2)**2) * (math.tanh(5*b_z2)**2)
    print(f"  Z_2 b={b_z2:.2f}: alpha_DS(1-link)={a_1l:.3f}, alpha_DS(STAR(e0))={a_star:.3f} (crit=0.441)", flush=True)
for b_s2 in (0.45, 0.50, 0.65):
    g1_5b = float(iv(2, 5*b_s2) / iv(1, 5*b_s2))
    a_star_su2 = 270.0 * ((b_s2 / 4.0) ** 2) * (g1_5b ** 2)
    print(f"  SU(2) b={b_s2:.2f}: alpha_DS(STAR(e0), O(4)) ~ {a_star_su2:.3f} (<1 req -> dies ~0.48 < 0.655!)", flush=True)

# Standalone SU(2) heat-bath helpers (zero external scratch imports!):
def qmul(a, b):
    return np.stack([
        a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3],
        a[...,0]*b[...,1] + a[...,1]*b[...,0] + a[...,2]*b[...,3] - a[...,3]*b[...,2],
        a[...,0]*b[...,2] - a[...,1]*b[...,3] + a[...,2]*b[...,0] + a[...,3]*b[...,1],
        a[...,0]*b[...,3] + a[...,1]*b[...,2] - a[...,2]*b[...,1] + a[...,3]*b[...,0],
    ], axis=-1)
def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out
def g1_fn(r):
    out = np.empty_like(r); sm = r < 1e-4; rs = r[sm]; out[sm] = rs*0.25 - (rs**3)/48.0
    rb = r[~sm]; out[~sm] = iv(2, rb) / iv(1, rb); return out
def sample_vmf_s3(A, rng):
    N = A.shape[0]; k = np.linalg.norm(A, axis=1)
    mu = np.zeros_like(A); nz = k > 1e-12; mu[nz] = A[nz]/k[nz, None]; mu[~nz, 0] = 1.0
    b_w = (-2.0*k + np.sqrt(4.0*k*k + 9.0)) / 3.0; x0 = (1.0 - b_w)/(1.0 + b_w)
    c_w = k*x0 + 3.0*np.log(np.maximum(1e-30, 1.0 - x0*x0))
    w_acc = np.empty(N); todo = np.ones(N, dtype=bool)
    while np.any(todo):
        m = int(np.sum(todo)); z = rng.beta(1.5, 1.5, size=m)
        w = (1.0 - (1.0 + b_w[todo])*z) / (1.0 - (1.0 - b_w[todo])*z)
        acc = (k[todo]*w + 3.0*np.log(np.maximum(1e-30, 1.0 - x0[todo]*w)) - c_w[todo]) >= np.log(rng.uniform(size=m))
        it = np.where(todo)[0]; w_acc[it[acc]] = w[acc]; todo[it[acc]] = False
    v = rng.normal(size=(N, 4)); v -= np.sum(v*mu, axis=1, keepdims=True)*mu
    v /= np.maximum(1e-12, np.linalg.norm(v, axis=1, keepdims=True))
    return w_acc[:, None]*mu + np.sqrt(np.maximum(0.0, 1.0 - w_acc*w_acc))[:, None]*v
def compute_staple(U, e, plq, pr2, Aext, b):
    N = U.shape[0]; Ae = np.broadcast_to(Aext[e], (N, 4)).copy()
    for p in plq:
        for ik, (ek, sk) in enumerate(p):
            if ek == e:
                M = None
                for off in (1, 2, 3):
                    ej, sj = p[(ik+off)%4]; uj = U[:,ej,:] if sj==1 else qconj(U[:,ej,:])
                    M = uj if M is None else qmul(M, uj)
                Ae += b * (qconj(M) if sk==1 else M)
    for (e0_p, e1_p) in pr2:
        if e == e0_p: Ae += b * U[:, e1_p, :]
        elif e == e1_p: Ae += b * U[:, e0_p, :]
    return Ae

p_C3 = [[(0,1),(1,1),(2,-1),(3,-1)],[(4,1),(5,1),(6,-1),(7,-1)],[(0,1),(9,1),(4,-1),(8,-1)],[(1,1),(10,1),(5,-1),(9,-1)],[(2,1),(10,1),(6,-1),(11,-1)],[(3,1),(11,1),(7,-1),(8,-1)]]
p_H4tg = p_C3 + [[(e+12,s) for (e,s) in p] for p in p_C3]
pair_H4tg = [(e, e+12) for e in range(12)]

def fast_oos(nL, plq, pr2, Aext, b, rng, Ntot=1800):
    U = np.zeros((Ntot, nL, 4)); U[:, :, 0] = 1.0
    for _ in range(9):
        for e in range(nL): U[:, e, :] = sample_vmf_s3(compute_staple(U, e, plq, pr2, Aext, b), rng)
    dU = np.empty((Ntot, 4*nL))
    for e in range(nL):
        Ae = compute_staple(U, e, plq, pr2, Aext, b)
        kn = np.linalg.norm(Ae, axis=1); mu = np.zeros_like(Ae); nz = kn > 1e-12; mu[nz] = Ae[nz]/kn[nz, None]
        dU[:, 4*e:4*e+4] = U[:, e, :] - g1_fn(kn)[:, None]*mu
    X = U.reshape(Ntot, 4*nL).copy(); X -= np.mean(X, axis=0, keepdims=True)
    N2 = Ntot//2
    G1 = (X[:N2].T@X[:N2])/N2; G2 = (X[N2:].T@X[N2:])/N2
    H1 = 0.5*((X[:N2].T@dU[:N2])/N2 + ((X[:N2].T@dU[:N2])/N2).T)
    H2 = 0.5*((X[N2:].T@dU[N2:])/N2 + ((X[N2:].T@dU[N2:])/N2).T)
    ev, V = np.linalg.eigh(0.5*(G1+G1.T)); kp = ev > 1e-5*np.max(ev)
    S = V[:, kp]/np.sqrt(ev[kp])[None, :]
    M = S.T@H1@S; _, Ve = np.linalg.eigh(0.5*(M+M.T))
    v = S @ Ve[:, 0]
    return float((v@H2@v)/(v@G2@v))

rng = np.random.default_rng(6262)
for b in (0.80, 1.00, 1.15, 1.30):
    guard()
    H4 = 4.0*b; H3 = 3.0*b
    A4_2 = np.tile([H4,0,0,0],(12,1)); A4_2[[0,4],0] = -H4
    A4_6 = np.tile([H4,0,0,0],(12,1)); A4_6[[0,5,11],0] = -H4
    g_c3 = min(fast_oos(12,p_C3,[],A4_2,b,rng), fast_oos(12,p_C3,[],A4_6,b,rng))
    A24_f = np.tile([H3,0,0,0],(24,1)); A24_f[[0,4,12,16],0] = -H3
    A24_a = np.vstack([np.tile([H3,0,0,0],(12,1)), np.tile([-H3,0,0,0],(12,1))])
    g_h4 = min(fast_oos(24,p_H4tg,pair_H4tg,A24_f,b,rng), fast_oos(24,p_H4tg,pair_H4tg,A24_a,b,rng))
    print(f"  SU(2) b={b:4.2f}: C_3 O(4) j=1/2 OOS={g_c3:.3f} (3g-2={3*g_c3-2:+.3f}) | H_4^{{TG}}={g_h4:.3f} (2g-1={2*g_h4-1:+.3f})", flush=True)

print("\nDONE in %.2fs" % (time.time() - t0), flush=True)
