import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"
import sys, math, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

peak_bytes = 200000000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes/1e9), flush=True)
t0 = time.time()
def guard():
    if time.time() - t0 > 120:
        raise SystemExit(3)

# =============================================================================
# 1. EXACT TEST OF ||A_{n,m}(I, g)||_{S_4} <= ||A_{n,m}(I, I)||_{S_4}
#    AND EXACT ANALYTIC TRIANGLE-INEQUALITY UPPER BOUND OVER psi_k >= 0!!
# =============================================================================
print("=== 1. EXACT ||A_{n,m}(I, g)||_{S_4} VS ||A_{n,m}(I, I)||_{S_4} & ANALYTIC k-SUM BOUND ===", flush=True)
bv = 5.40
rg_psi, wg_psi = np.polynomial.legendre.leggauss(44); rg_psi = 0.5*math.pi*(rg_psi+1.0); wg_psi = 0.5*math.pi*wg_psi
ml = float(np.min(fc.exact_phi_beta(bv, rg_psi)))
nr, nt, nphi, M_max = 20, 12, 22, 8
r_q, wr_q = np.polynomial.legendre.leggauss(nr); r_q = 0.5*math.pi*(r_q+1.0); wr_q = 0.5*math.pi*wr_q
u_q, wu_q = np.polynomial.legendre.leggauss(nt); sin_t = np.sqrt(np.maximum(0.0, 1.0 - u_q**2))
W_2d = np.outer((1.0/math.pi)*(np.sin(r_q)**2)*wr_q, wu_q).reshape(-1)
R_2d = np.repeat(r_q, nt); U_2d = np.tile(u_q, nr); ST_2d = np.tile(sin_t, nr)
CR_2d = np.cos(R_2d); SR_2d = np.sin(R_2d); N2 = nr * nt
c_base = np.outer(CR_2d, CR_2d) + np.outer(SR_2d*U_2d, SR_2d*U_2d)
c_amp  = np.outer(SR_2d*ST_2d, SR_2d*ST_2d)
phis = 2.0*math.pi*np.arange(nphi)/nphi
K2_m = np.zeros((M_max + 1, N2, N2))
for p_i in range(nphi):
    cd = np.clip(c_base + c_amp * math.cos(phis[p_i]), -1.0, 1.0)
    Kv = np.exp(-np.clip(2.0*(fc.exact_phi_beta(bv, np.arccos(cd).reshape(-1)) - ml), 0., 500.)).reshape(N2, N2)
    for m in range(M_max + 1): K2_m[m] += Kv * math.cos(m * phis[p_i])
K2_m /= nphi
K1_2d = np.exp(-np.clip(fc.exact_phi_beta(bv, R_2d) - ml, 0., 500.))
sqW_K1 = np.sqrt(K1_2d * W_2d)
psi_vals = np.zeros(len(rg_psi))
for gi, rg_val in enumerate(rg_psi):
    cw = np.clip(CR_2d*math.cos(rg_val) - SR_2d*math.sin(rg_val)*U_2d, -1.0, 1.0)
    K1_wg = np.exp(-np.clip(fc.exact_phi_beta(bv, np.arccos(cw)) - ml, 0., 500.))
    sqW_K1g = np.sqrt(K1_wg * W_2d)
    tr4 = 0.0
    for m in range(M_max + 1):
        sv = np.linalg.svd((sqW_K1[:, None] * K2_m[m]) * sqW_K1g[None, :], compute_uv=False)
        tr4 += (1.0 if m == 0 else 2.0) * float(np.sum(sv**4))
    psi_vals[gi] = (tr4 ** 0.25) * math.exp(-3.0*ml)
ks = np.arange(1, 21, dtype=np.float64)
b_psi = (2.0/math.pi)*np.sin(rg_psi)[None,:]*np.sin(ks[:,None]*rg_psi[None,:])*wg_psi[None,:]
psi_k = np.maximum(0.0, b_psi @ psi_vals)

# EXACT ANALYTIC REPRESENTATION OF A_{n,m}(I, g) VIA CHARACTER EXPANSION OF Psi(t g b^{-1})!
# Look!
#   A_{n,m}(I, g) = sum_{k>=1} psi_k * int db dt K1(b) K1(t) chi_k(t g b^{-1}) (D^{(n)}(b) x D^{(m)}(t))
#   chi_k(t g b^{-1}) = sum_{r,s,l} D^{(k)}_{rs}(t) D^{(k)}_{sl}(g) conj(D^{(k)}_{rl}(b))
# For fixed k, define the LINEAR MAPS:
#   L^{(n,k)}: End(V_k) -> End(V_n)  via  (L^{(n,k)}(X))_{ij} = int db K1(b) D^{(n)}_{ij}(b) Tr(X D^{(k)}(b)^dag)
# Wait: since K1(b) = sum_p a1(p) chi_p(b) is a class function,
#   int db K1(b) D^{(n)}_{ij}(b) conj(D^{(k)}_{rl}(b)) = sum_{p} (a1(p)/p) * <n, i; k*, r | p, m> <p, m | n, j; k*, l> !
# Even simpler: compute the exact tensor T^{(n,k)}[i, j, r, l] = int db K1(b) D^{(n)}_{ij}(b) conj(D^{(k)}_{rl}(b))!
# Because T^{(n,k)} is an exact projector sum over p in {|n-k|+1 .. n+k-1} with weight a1(p)/p, we can build T^{(n,k)}
# EXACTLY in 5 lines using CG matrices!
def build_CG_full(n, k):
    """Unitary CG matrix C of shape (n*k, n*k) decomposing V_n x V_k = oplus_p V_p; returns list of (p, cols_slice)."""
    j1 = 0.5*(n - 1); j2 = 0.5*(k - 1)
    ms1 = np.arange(-j1, j1 + 0.5, 1.0); ms2 = np.arange(-j2, j2 + 0.5, 1.0)
    # Build J_tot^2 on n*k space
    dim = n * k
    H = np.zeros((dim, dim))
    for i1 in range(n):
        for i2 in range(k):
            idx = i1*k + i2; m1, m2 = ms1[i1], ms2[i2]
            H[idx, idx] = j1*(j1+1.0) + j2*(j2+1.0) + 2.0*m1*m2
            if i1+1 < n and i2-1 >= 0:
                v = math.sqrt((j1*(j1+1.0)-m1*(m1+1.0))*(j2*(j2+1.0)-m2*(m2-1.0)))
                H[idx, (i1+1)*k + (i2-1)] = v
            if i1-1 >= 0 and i2+1 < k:
                v = math.sqrt((j1*(j1+1.0)-m1*(m1-1.0))*(j2*(j2+1.0)-m2*(m2+1.0)))
                H[idx, (i1-1)*k + (i2+1)] = v
    ev, ec = np.linalg.eigh(H)
    blocks = []
    idx = 0
    for p in range(abs(n - k) + 1, n + k, 2):
        # J = (p-1)/2 -> dim = p
        J = 0.5*(p - 1); target = J*(J+1.0)
        cols = [c for c in range(dim) if abs(ev[c] - target) < 1e-6]
        assert len(cols) == p
        blocks.append((p, ec[:, cols]))
    return blocks

# Exact a1(p) for p = 1..40!
rg200, wg200 = np.polynomial.legendre.leggauss(200); rg200 = 0.5*math.pi*(rg200+1.0); wg200 = 0.5*math.pi*wg200
ps40 = np.arange(1, 41, dtype=np.float64)
K1_200 = np.exp(-np.clip(fc.exact_phi_beta(bv, rg200) - ml, 0., 500.))
a1_40 = ((2.0/math.pi)*np.sin(rg200)[None,:]*np.sin(ps40[:,None]*rg200[None,:])*wg200[None,:]) @ K1_200 * math.exp(-ml)

# Wait: conj(D^{(k)}(b)) = U_k D^{(k)}(b) U_k^dag where U_k is the symplectic/time-reversal matrix on V_k!
# Specifically, for D^{(k)}(exp(i r n.sigma)): U_k[m, -m] = (-1)^{j - m} satisfies U_k D^{(k)}(b) U_k^T = conj(D^{(k)}(b))!
def symp_U(k):
    j = 0.5*(k - 1); U = np.zeros((k, k))
    for i in range(k):
        m = -j + i; i_neg = k - 1 - i
        U[i, i_neg] = (-1.0) ** int(round(j - m))
    return U

def build_T_nk(n, k):
    """Exact T^{(n,k)}[i, j, r, l] = int db K1(b) D^{(n)}_{ij}(b) conj(D^{(k)}_{rl}(b))."""
    # Using conj(D^{(k)}) = U D^{(k)} U^T -> int db K1(b) (D^{(n)}(b) x D^{(k)}(b)) = sum_p (a1(p)/p) P_p!
    blocks = build_CG_full(n, k)
    P_sum = np.zeros((n*k, n*k))
    for p, Vp in blocks:
        P_sum += (a1_40[p - 1] / p) * (Vp @ Vp.T)
    P4 = P_sum.reshape(n, k, n, k) # P4[i, r', j, l'] = int K1 D^n_{ij} D^k_{r'l'}
    Uk = symp_U(k)
    # conj(D^k_{rl}) = sum_{r',l'} U_{r,r'} D^k_{r',l'} U_{l,l'}
    return np.einsum("ra,lb,iajb->ijrl", Uk, Uk, P4)

def build_M_nk(m, k):
    """Exact M^{(m,k)}[a, b, r, s] = int dt K1(t) D^{(m)}_{ab}(t) D^{(k)}_{rs}(t)."""
    blocks = build_CG_full(m, k)
    P_sum = np.zeros((m*k, m*k))
    for p, Vp in blocks:
        P_sum += (a1_40[p - 1] / p) * (Vp @ Vp.T)
    return P_sum.reshape(m, k, m, k).transpose(0, 2, 1, 3) # [a, b, r, s]

# Test A_{n,m}(I, g) for g = exp(r_g e_3) -> D^{(k)}(g) = diag(exp(2 i m_k r_g))!
# A_{n,m}(I, g)[i, a, j, b] = sum_k psi_k * sum_{r, s} T^{(n,k)}[i, j, r, s] * M^{(m,k)}[a, b, r, s] * e^{2 i m_s r_g}
# WAIT A SECOND! Look at the formula:
#   chi_k(t g b^{-1}) = sum_{r,s,l} D^k_{rs}(t) D^k_{sl}(g) conj(D^k_{rl}(b))
#   With g = exp(r_g e_3): D^k_{sl}(g) = delta_{sl} * e^{2 i m_s r_g}!
#   So A_{n,m}(I, g)[i, a; j, b] = sum_k psi_k * sum_{r, s} T^{(n,k)}[i, j, r, s] * M^{(m,k)}[a, b, r, s] * e^{2 i m_s r_g}!!
# CHECK THIS EXACT FORMULA!
K_cut = 10
max_ratio_all = 0.0; worst_pair = None
for n in range(1, 6):
    for m in range(n, 6):
        guard()
        # Precompute per-k tensor C_k[s, i*m+a, j*m+b] = sum_r T[i,j,r,s] * M[a,b,r,s]!
        Ck_list = []
        tri_bound = 0.0
        for k in range(1, K_cut + 1):
            if psi_k[k-1] < 1e-12: continue
            Tnk = build_T_nk(n, k); Mmk = build_M_nk(m, k)
            # Ck[s, i, a, j, b] = sum_r Tnk[i,j,r,s] * Mmk[a,b,r,s]
            Ck = np.einsum("ijrs,abrs->siajb", Tnk, Mmk).reshape(k, n*m, n*m)
            Ck_list.append((k, psi_k[k-1], Ck))
            # Check triangle inequality term: ||sum_s Ck[s]||_{S_4} at g=I vs worst g!
            Ak0 = np.sum(Ck, axis=0)
            sv0 = np.linalg.svd(Ak0, compute_uv=False)
            tri_bound += psi_k[k-1] * (float(np.sum(sv0**4)) ** 0.25)
        # Evaluate ||A_{n,m}(I, g)||_{S_4} over r_g in [0, pi]!
        A0 = sum(pk * np.sum(Ck, axis=0) for (_, pk, Ck) in Ck_list)
        s0 = float(np.sum(np.linalg.svd(A0, compute_uv=False)**4)) ** 0.25
        mx_r = 1.0; mx_rg = 0.0
        for rg_v in np.linspace(0.0, math.pi, 32):
            Ag = np.zeros((n*m, n*m), dtype=np.complex128)
            for k, pk, Ck in Ck_list:
                j = 0.5*(k - 1); ms = np.arange(-j, j + 0.5, 1.0)
                ph_g = np.exp(2j * ms * rg_v)
                Ag += pk * np.einsum("s,sab->ab", ph_g, Ck)
            sg = float(np.sum(np.linalg.svd(Ag, compute_uv=False)**4)) ** 0.25
            rat = sg / max(s0, 1e-30)
            if rat > mx_r + 1e-12: mx_r = rat; mx_rg = rg_v
        if mx_r > max_ratio_all: max_ratio_all = mx_r; worst_pair = (n, m, mx_rg)
        if n == m or (n <= 3 and m <= 4):
            print("  (n=%d, m=%d) | max_g ||A(g)||_S4 / ||A(I)||_S4 = %.6f (at r_g=%.2f) | k-tri/||A(I)|| = %.4f" % (
                n, m, mx_r, mx_rg, tri_bound/max(s0, 1e-30)), flush=True)
print("  OVERALL MAX over ALL (n,m) in {1..5}^2, 32 r_g in [0,pi]: %.6f at %s" % (max_ratio_all, str(worst_pair)), flush=True)

# ALSO check: FOR FIXED k, IS ||A_{n,m; k}(g)||_{S_4} <= ||A_{n,m; k}(I)||_{S_4} OR CAN SINGLE k GROW?!
# Let's check for k=2,3,4 on (n=2,m=2) and (n=2,m=3)!
print("\n  Single-k check for (n=2,m=2) and (n=2,m=3):", flush=True)
for (n, m) in [(2,2), (2,3), (3,3)]:
    for k in [2, 3, 4]:
        Tnk = build_T_nk(n, k); Mmk = build_M_nk(m, k)
        Ck = np.einsum("ijrs,abrs->siajb", Tnk, Mmk).reshape(k, n*m, n*m)
        s0 = float(np.sum(np.linalg.svd(np.sum(Ck, axis=0), compute_uv=False)**4)) ** 0.25
        mx = 0.0
        for rg_v in np.linspace(0.0, math.pi, 32):
            j = 0.5*(k - 1); ms = np.arange(-j, j + 0.5, 1.0)
            Ag = np.einsum("s,sab->ab", np.exp(2j*ms*rg_v), Ck)
            mx = max(mx, float(np.sum(np.linalg.svd(Ag, compute_uv=False)**4)) ** 0.25)
        print("    (n=%d,m=%d,k=%d): max_g/at_I = %.6f" % (n, m, k, mx/max(s0, 1e-30)), flush=True)

print("DONE diag_wave23_Anm_and_dPmax! Elapsed: %.2fs" % (time.time() - t0), flush=True)
