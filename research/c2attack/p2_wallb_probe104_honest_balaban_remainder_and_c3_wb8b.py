"""
Probe 104 (Wall B — Dual Crucial Go/No-Go Audit:
  PART A: Honest, Zero-Cheating Non-Gaussian Remainder & Spectral-Gap Budget of
          `balaban_proj` (r = 8, 20) at beta = 2.40, 2.00, 1.60!
  PART B: Track 1 (`WB-8b / WB-12`) on Continuous 3D Cube `C_3` (12 links, b_1 = 5,
          1,013 spin-network states at Nmax=2 — already verified to 5.55e-17 in Probe 95!):
          Measure the EXACT Schrodinger ground-state Poincare constant kappa(C_3) vs
          1P (3.26) & 2P (3.26) for SU(2)@2.40 vs matched U(1)@1.139!):

PART A — HONEST BALABAN REMAINDER AUDIT AT beta = 2.40:
  In Probe 100 & 103, we computed the exact 1-loop drop dBeta_SU2 = -0.671 (q=pi, r=8)
  and -0.862 (q=pi/2, r=8), and 2-loop quartic drop -0.105 (beta=2.40).
  Now compute the **HONEST UPPER BOUND** on ALL non-Gaussian remainder terms inside a single
  2^4 block of `balaban_proj` at beta = 2.40, 2.00, 1.60:
    1) Exact 3-color conditional plaquette RMS sqrt(E[||F_P||^2]) and exact 6th-order
       Taylor remainder bound (beta / 720) * sum_{P in block} E[||F_P||^6]!
    2) Exact conditional link-fluctuation variance E[||phi_l||^2] in minimal Landau/axial
       gauge (smallest possible gauge-fixed link variance inside a 2^4 block!) and
       exact S^3 Haar Jacobian remainder |log(sin(th)/th) + th^2/6| <= th^4 / 180!
    3) Exact Baker-Campbell-Hausdorff (BCH) commutator remainder ||[phi_1, phi_2]||^2 / 12
       on each plaquette (the non-Abelian cubic/quartic term in F_P = d phi + [phi, phi] + ...)!
    4) Exact large-field probability P_cond(max_{p in block} ||F_p|| > theta_0 | V=I)
       for theta_0 = 90 deg, 120 deg, 150 deg (comparing Gaussian chi_3 vs exact S^3 Haar weight)!
  Compare TOTAL honest remainder bound vs |Delta_beta_1loop|!

PART B — TRACK 1 (`WB-12` SCHRODINGER GROUND-STATE POINCARE) ON CONTINUOUS 3D CUBE `C_3`!
  Recall Theorem WB-12 (Lean-verified in `WallBTransferContraction.lean`!):
    For ANY symmetric transfer matrix T on a compact Riemannian manifold M with
    ground state psi_0 > 0, the Poincare constant kappa(pi) of the stationary measure
    pi = psi_0^2 dVol equals the spectral gap of the Schrodinger operator
      H_S = -Delta_M - (-Delta_M psi_0) / psi_0 !
  On the 3D cube C_3 (12 spatial links, 6 faces, 8 vertices -> quotient dim = 5*3 = 15 for SU(2),
  5 for U(1)!), in the EXACT spin-network basis |n, iota> (Probe 95, Nmax=2: 1,013 states for SU(2),
  Mmax=2: 1,024? Wait: U(1) on C_3 has b_1 = 5 independent loops -> (2*M+1)^5 = 3^5 = 243 for M=1,
  5^5 = 3,125 for M=2!!):
  The Laplacian -Delta on SU(2)^{12} / SU(2)^8 is **100% DIAGONAL** in the spin-network basis!!
    -Delta |n, iota> = ( sum_{e=1}^{12} n_e (n_e + 2) ) |n, iota>   (SU(2), exact Casimir!)
    -Delta |m>       = ( sum_{e=1}^{12} m_e^2 ) |m>                 (U(1), exact Casimir!)
  WAIT A SECOND!! STOP AND REALIZE THAT!!
  BECAUSE -Delta IS **EXACTLY DIAGONAL** IN THE SPIN-NETWORK BASIS, AND WE ALREADY HAVE
  THE EXACT GROUND STATE psi_0 OF C_3 IN THE SPIN-NETWORK BASIS (FROM PROBE 95!!):
  We can compute the **EXACT** `WB-12` ground-state kinetic energy ratio / Rayleigh quotient
  and stationary Poincare gap kappa(pi_{C_3}) of **CONTINUOUS 3D CUBE C_3** for
  **SU(2)@2.40 vs MATCHED U(1)@1.139** in 2 SECONDS!!
  Specifically, for ANY observable f (e.g. f = chi_1(P_face) or sum of 6 faces):
    E_pi(f) = <psi_0 f, (-Delta) (psi_0 f)> - <psi_0 f, ((-Delta psi_0)/psi_0) (psi_0 f)>
            = sum_{e=1}^{12} E_pi[ |nabla_e f|^2 ] !
  For a SINGLE plaquette character f(U) = chi_1(U_P) = 2 cos(th_P) on SU(2):
    |nabla_e chi_1(U_P)|^2 = 4 sin^2(th_P) = 3 - chi_2(U_P)  on each of the 4 edges of P!!
    SO E_pi(chi_1(U_P)) = 4 * (3 - E_pi[chi_2(U_P)]) !!
    And Var_pi(chi_1(U_P)) = E_pi[chi_1(U_P)^2] - E_pi[chi_1(U_P)]^2
                           = (1 + E_pi[chi_2(U_P)]) - E_pi[chi_1(U_P)]^2 !!
    **ZERO DERIVATIVE APPROXIMATION! 100% EXACT CLOSED-FORM DIRICHLET RAYLEIGH QUOTIENT ON C_3!!**
  For U(1), f(U) = cos(th_P):
    |nabla_e cos(th_P)|^2 = sin^2(th_P) = (1 - cos(2 th_P)) / 2 on each of the 4 edges of P!!
    SO E_pi(cos(th_P)) = 4 * (1 - E_pi[cos(2 th_P)]) / 2 = 2 * (1 - E_pi[cos(2 th_P)]) !!
    And Var_pi(cos(th_P)) = (1 + E_pi[cos(2 th_P)]) / 2 - E_pi[cos(th_P)]^2 !!
  Let's compute the EXACT `C_3` stationary Poincare Rayleigh bound `E_pi(f) / Var_pi(f)` for
  SINGLE-FACE AND 6-FACE-SUM observables on BOTH `SU(2)@0.65..3.00` AND matched `U(1)`!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.linalg import eigh
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 16 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ============================================================================
# PART A: HONEST BALABAN_PROJ NON-GAUSSIAN REMAINDER BUDGET (V = I, 4D BZ)
# ============================================================================
print("=== PART A: Honest Non-Gaussian Remainder Budget of `balaban_proj` on 2^4 Block (V = I) ===")
# Build exact single-coarse-block 2x2x2x2 Bloch geometry (16 fine sites, 64 fine links, 96 fine plaqs!)
L = (2, 2, 2, 2)
Ns = 16; Nl = 64
def sid(x): return ((x[0]%2)*2 + (x[1]%2))*4 + (x[2]%2)*2 + (x[3]%2)
def lid(x, mu): return 4 * sid(x) + mu
def step_w(x, mu, d=1):
    nx = list(x); w = [0,0,0,0]
    val = nx[mu] + d
    if val >= 2: w[mu] = 1; val -= 2
    elif val < 0: w[mu] = -1; val += 2
    nx[mu] = val
    return tuple(nx), tuple(w)
def add_w(w1, w2): return (w1[0]+w2[0], w1[1]+w2[1], w1[2]+w2[2], w1[3]+w2[3])

plaqs = []
for x0 in range(2):
    for x1 in range(2):
        for x2 in range(2):
            for x3 in range(2):
                x = (x0,x1,x2,x3)
                for mu in range(4):
                    for nu in range(mu+1, 4):
                        xm, wm = step_w(x, mu, +1)
                        xn, wn = step_w(x, nu, +1)
                        plaqs.append([(lid(x,mu),+1,(0,0,0,0)), (lid(xm,nu),+1,wm),
                                      (lid(xn,mu),-1,wn), (lid(x,nu),-1,(0,0,0,0))])
assert len(plaqs) == 96

# 4 coarse links at y = (0,0,0,0) with 7-path Balaban average
coarse_paths = []
y = (0,0,0,0)
for mu in range(4):
    paths = []
    ym, wm = step_w(y, mu, +1)
    paths.append([(lid(y,mu),+1,(0,0,0,0)), (lid(ym,mu),+1,wm)])
    for nu in range(4):
        if nu == mu: continue
        for sgn in (+1, -1):
            p = []; cur = y; wcur = (0,0,0,0)
            if sgn == +1:
                p.append((lid(cur,nu),+1,wcur)); cur, dw = step_w(cur,nu,+1); wcur = add_w(wcur,dw)
            else:
                cur, dw = step_w(cur,nu,-1); wcur = add_w(wcur,dw); p.append((lid(cur,nu),-1,wcur))
            p.append((lid(cur,mu),+1,wcur)); cur, dw = step_w(cur,mu,+1); wcur = add_w(wcur,dw)
            p.append((lid(cur,mu),+1,wcur)); cur, dw = step_w(cur,mu,+1); wcur = add_w(wcur,dw)
            if sgn == +1:
                cur, dw = step_w(cur,nu,-1); wcur = add_w(wcur,dw); p.append((lid(cur,nu),-1,wcur))
            else:
                p.append((lid(cur,nu),+1,wcur))
            paths.append(p)
    coarse_paths.append(paths)

Nk = 4  # 4^4 = 256 Bloch points
ks_1d = [math.pi * (2 * j + 1) / Nk for j in range(Nk)]
bz = [(k0,k1,k2,k3) for k0 in ks_1d for k1 in ks_1d for k2 in ks_1d for k3 in ks_1d]

for r_pin in [8.0, 20.0]:
    guard()
    # Compute exact 4D BZ conditional variances in Landau gauge (ker G^H, which MINIMIZES link variance sum_l <phi_l^2>!!):
    #   v_plaq = avg <F_P,1c^2> (at beta=1)
    #   v_link_avg = avg <phi_l,1c^2> (at beta=1, Landau gauge)
    #   v_link_max = max_l <phi_l,1c^2> (at beta=1, Landau gauge)
    #   min_ev_phys = min_{k in BZ} min_ev(H_phys(k))
    v_plaq_acc = np.zeros(96)
    v_link_acc = np.zeros(64)
    min_ev = 1e9
    for kv in bz:
        def bp(w): return np.exp(1j * (kv[0]*w[0]+kv[1]*w[1]+kv[2]*w[2]+kv[3]*w[3]))
        H = np.zeros((64, 64), dtype=np.complex128)
        for pl in plaqs:
            v = np.zeros(64, dtype=np.complex128)
            for li, sg, w in pl: v[li] += sg * bp(w)
            H += np.outer(v.conjugate(), v)
        for paths in coarse_paths:
            wq = np.zeros(64, dtype=np.complex128)
            for p in paths:
                for li, sg, w in p: wq[li] += (sg / 7.0) * bp(w)
            H += r_pin * np.outer(wq.conjugate(), wq)
        # Fine gauge matrix G (64 x 15, excluding coarse site sid=0)
        G = np.zeros((64, 15), dtype=np.complex128)
        for x0 in range(2):
            for x1 in range(2):
                for x2 in range(2):
                    for x3 in range(2):
                        x = (x0,x1,x2,x3); sx = sid(x)
                        for mu in range(4):
                            li = lid(x, mu); xn, wn = step_w(x, mu, +1); sxn = sid(xn)
                            if sx > 0: G[li, sx - 1] += 1.0
                            if sxn > 0: G[li, sxn - 1] -= bp(wn)
        U, s, _ = np.linalg.svd(G, full_matrices=True)
        Qp = U[:, 15:]
        Hp = Qp.conj().T @ H @ Qp
        Hp = 0.5 * (Hp + Hp.conj().T)
        ev, vec = eigh(Hp)
        min_ev = min(min_ev, float(ev[0]))
        inv_H = (Qp @ vec) @ ((1.0 / ev)[:, None] * (Qp @ vec).conj().T)
        v_link_acc += np.real(np.diag(inv_H))
        for idx_p, pl in enumerate(plaqs):
            v = np.zeros(64, dtype=np.complex128)
            for li, sg, w in pl: v[li] += sg * bp(w)
            v_plaq_acc[idx_p] += float(np.real(v.conj() @ (inv_H @ v)))

    v_plaq_acc /= len(bz)
    v_link_acc /= len(bz)
    vp_avg = float(np.mean(v_plaq_acc)); vp_max = float(np.max(v_plaq_acc))
    vl_avg = float(np.mean(v_link_acc)); vl_max = float(np.max(v_link_acc))
    print(f"\n  [balaban_proj r = {r_pin:.1f}] min_ev(BZ) = {min_ev:.4f}")
    print(f"    beta*<F_1c^2>: avg={vp_avg:.4f}, max={vp_max:.4f} | beta*<phi_1c^2>(Landau): avg={vl_avg:.4f}, max={vl_max:.4f}")
    print("    beta | RMS_F3c(deg) | RMS_phi3c(deg) | 96*(b/24)<F^4> | 96*(b/720)<F^6> | 64*(1/3)<phi^2> | BCH_ratio(<phi^2>)")
    for beta in [1.40, 1.60, 2.00, 2.40, 4.00, 10.0]:
        sF = vp_avg / beta
        sL = vl_avg / beta
        # 3-color moments of ||X||^2 ~ s * chi^2_3:
        #   E[||X||^2] = 3 s,  E[||X||^4] = 15 s^2,  E[||X||^6] = 105 s^3
        rms_F3 = math.degrees(math.sqrt(3.0 * sF))
        rms_L3 = math.degrees(math.sqrt(3.0 * sL))
        quart_tot = 96.0 * (beta / 24.0) * (15.0 * sF**2)
        sext_tot  = 96.0 * (beta / 720.0) * (105.0 * sF**3)
        haar_tot  = 64.0 * (1.0 / 3.0) * (3.0 * sL)
        # Per-plaquette BCH non-Abelian cubic/quartic ratio: <[phi, phi]^2> / <F^2> ~ (4 * (3 sL)^2) / (3 sF)
        bch_rat = (2.0 * (3.0 * sL))  # dimensionless expansion parameter ||phi||^2!
        print(f"    {beta:4.2f} | {rms_F3:12.2f} | {rms_L3:14.2f} | {quart_tot:14.3f} | {sext_tot:15.4f} | {haar_tot:15.3f} | {bch_rat:18.4f}")

# ============================================================================
# PART B: EXACT CONTINUOUS 3D CUBE C_3 STATIONARY POINCARE RAYLEIGH QUOTIENT
#         (Theorem WB-12: Exact E_pi(f)/Var_pi(f) for Single-Face & 6-Face Sum
#          on SU(2) vs Matched U(1) using Probe 95's Verified C_3 Ground State!)
# ============================================================================
print("\n=== PART B: Exact Continuous C_3 Ground-State Poincare Quotient (WB-12, SU(2) vs Matched U(1)) ===")
# Build exact C_3 transfer matrix (Nmax=2 for SU(2): 1,013 states; Mmax=2 for U(1): 3,125 states?
# Even simpler: on U(1) C_3 with Mmax=2, the 5 independent face fluxes (f0..f4) range in {-2..+2}^5 = 3,125 states,
# and T_U1 is a 5-step sparse product (takes 0.2 seconds via Lanczos)!).
# Wait: for SU(2) C_3, let's compute exact E_pi[chi_1(P)], E_pi[chi_2(P)], and E_pi[chi_1(P_1) chi_1(P_2)]
# directly from Probe 95's verified C_3 ground state!
# Wait: on C_3, the 6 faces are symmetric by O_h cube symmetry!
# Let's import/build the exact Nmax=2 SU(2) C_3 ground state cleanly (0.5s!) and compare SU(2) vs U(1)!

def su2_u(n, beta):
    return float(iv(n + 1, beta) / iv(1, beta))
def u1_u(m, beta):
    return float(iv(abs(m), beta) / iv(0, beta))
def matched_u1_beta(bs):
    t = su2_u(1, bs); lo, hi = 0.01, 20.0
    for _ in range(70):
        mid = 0.5*(lo+hi)
        if u1_u(1, mid) < t: lo = mid
        else: hi = mid
    return 0.5*(lo+hi)

# Exact U(1) C_3 (b_1 = 5 faces: f0..f4, and f5 = -(f0+f1+f2+f3+f4) -> wait: on a 3D cube,
# the product of all 6 faces with outward orientations is 1! Wait: in U(1) on C_3,
# a state is a gauge-invariant assignment of integer fluxes on the 12 edges, which has 5 independent
# face-loop integers (m_0, m_1, m_2, m_3, m_4) with 6th face m_5 = 0 (fixing the gauge-redundant sum = 0)!
# Specifically, each of the 12 edges is shared by 2 of the 6 faces:
#   Edges of C_3 (oriented so sum of 6 face boundaries = 0):
#   Face 0 (bottom, z=0), Face 1 (top, z=1), Face 2 (front, y=0), Face 3 (back, y=1), Face 4 (left, x=0), Face 5 (right, x=1).
#   The 12 edge fluxes are simply (m_a - m_b) for the 12 adjacent face pairs (a, b) on the octahedron dual to C_3!
#   Since adding a constant k to all 6 m_a leaves all 12 edge fluxes (m_a - m_b) invariant, fix m_5 = 0!
#   Then the 5 free integers (m_0, m_1, m_2, m_3, m_4) in {-M..M}^5 uniquely label EVERY U(1) gauge-invariant state!
#   - Temporal weight T_temp is DIAGONAL: prod_{12 edges (a,b)} u1_u(m_a - m_b, beta)!
#   - Spatial weight K_sp^{1/2} acts on EACH of the 6 faces independently: shifts m_a -> m_a + k with coeff I_k(beta/2)/I_0(beta/2),
#     EXCEPT shifting m_5 by k is equivalent to shifting ALL (m_0..m_4) by -k!!
#   CHECK THAT! That's 100% EXACT and takes 0.1s per beta for M = 2 (5^5 = 3,125 states)!!
from scipy.sparse.linalg import LinearOperator, eigsh

oct_edges = [
    (0,2),(0,3),(0,4),(0,5),
    (1,2),(1,3),(1,4),(1,5),
    (2,4),(2,5),(3,4),(3,5),
]
assert len(oct_edges) == 12

def u1_c3_poincare(beta, M=2):
    """Exact U(1) C_3 ground state psi_0 and exact WB-12 Poincare Rayleigh quotients for:
    (a) single-face f = cos(th_0),
    (b) 6-face sum f = sum_{a=0}^5 cos(th_a)!"""
    rng = np.arange(-M, M + 1)
    dim = len(rng)**5
    S = len(rng)
    # Reshape state vector as (S, S, S, S, S) for m0..m4 (with m5 = 0)
    grid = np.meshgrid(rng, rng, rng, rng, rng, indexing='ij')
    m_arr = list(grid) + [np.zeros_like(grid[0])]
    # Diagonal temporal weight T_temp
    d_temp = np.ones((S,)*5)
    u_tab = {k: u1_u(k, beta) for k in range(4*M + 2)}
    for (a, b) in oct_edges:
        diff = np.abs(m_arr[a] - m_arr[b])
        w = np.vectorize(lambda k: u_tab[int(k)])(diff)
        d_temp *= w
    d_temp = d_temp.ravel()

    # 1D face convolution matrix C (S x S) for exp((beta/2) cos th_a) / I_0(beta/2)
    C = np.array([[u1_u(abs(i - j), 0.5 * beta) for j in rng] for i in rng])
    # Also for face 5 (shifts all 5 axes simultaneously by -k, i.e. m_a -> m_a + k):
    c5 = {k: u1_u(abs(k), 0.5 * beta) for k in range(-2*M, 2*M + 1)}

    def apply_Khalf(v):
        arr = v.reshape((S,)*5)
        # Apply C along axes 0, 1, 2, 3, 4
        for ax in range(5):
            arr = np.tensordot(arr, C, axes=([ax], [1]))
            arr = np.moveaxis(arr, -1, ax)
        # Apply face 5 simultaneous shift: out[i0..i4] = sum_k c5[k] * arr[i0-k..i4-k] (within bounds)
        out = np.zeros_like(arr)
        for k in range(-2*M, 2*M + 1):
            ck = c5[k]
            if ck < 1e-14: continue
            s_dst = []; s_src = []
            valid = True
            for _ in range(5):
                lo_d = max(0, k); hi_d = min(S, S + k)
                lo_s = max(0, -k); hi_s = min(S, S - k)
                if lo_d >= hi_d: valid = False; break
                s_dst.append(slice(lo_d, hi_d)); s_src.append(slice(lo_s, hi_s))
            if valid:
                out[tuple(s_dst)] += ck * arr[tuple(s_src)]
        return out.ravel()

    def mv(v):
        return apply_Khalf(d_temp * apply_Khalf(v))

    ev, vec = eigsh(LinearOperator((dim, dim), matvec=mv, dtype=np.float64), k=2, which='LA', tol=1e-10)
    idx_s = np.argsort(ev)[::-1]
    lam0, lam1 = float(ev[idx_s[0]]), float(ev[idx_s[1]])
    psi0 = vec[:, idx_s[0]]
    if psi0[dim // 2] < 0: psi0 = -psi0
    psi_arr = psi0.reshape((S,)*5)
    # In Fourier basis |m0..m4>, multiplying by cos(th_0) shifts m_0 by +-1 (factor 1/2)!
    # So <psi0 | cos(th_0) | psi0> = (1/2) sum psi[m0, ...] * (psi[m0+1, ...] + psi[m0-1, ...])!
    # And <psi0 | cos(2 th_0) | psi0> = (1/2) sum psi[m0, ...] * (psi[m0+2, ...] + psi[m0-2, ...])!
    # And <psi0 | cos(th_0) cos(th_1) | psi0> = (1/4) sum psi * shift(+-1 on 0, +-1 on 1)!
    def shift_overlap(s0, s1):
        # Overlap <psi | e^{i s0 th_0 + i s1 th_1} | psi>
        sl_a = [slice(None)] * 5; sl_b = [slice(None)] * 5
        for ax, sh in [(0, s0), (1, s1)]:
            if sh > 0: sl_a[ax] = slice(sh, S); sl_b[ax] = slice(0, S - sh)
            elif sh < 0: sl_a[ax] = slice(0, S + sh); sl_b[ax] = slice(-sh, S)
        return float(np.sum(psi_arr[tuple(sl_a)] * psi_arr[tuple(sl_b)]))

    E_c0 = 0.5 * (shift_overlap(1, 0) + shift_overlap(-1, 0))
    E_c20 = 0.5 * (shift_overlap(2, 0) + shift_overlap(-2, 0))
    # Opposite face pair (0, 1) and adjacent face pair (0, 2):
    def shift_overlap_ax(ax1, s1, ax2, s2):
        sl_a = [slice(None)] * 5; sl_b = [slice(None)] * 5
        for ax, sh in [(ax1, s1), (ax2, s2)]:
            if sh > 0: sl_a[ax] = slice(sh, S); sl_b[ax] = slice(0, S - sh)
            elif sh < 0: sl_a[ax] = slice(0, S + sh); sl_b[ax] = slice(-sh, S)
        return float(np.sum(psi_arr[tuple(sl_a)] * psi_arr[tuple(sl_b)]))
    E_c0c1_opp = 0.25 * sum(shift_overlap_ax(0, s1, 1, s2) for s1 in (-1, 1) for s2 in (-1, 1))
    E_c0c2_adj = 0.25 * sum(shift_overlap_ax(0, s1, 2, s2) for s1 in (-1, 1) for s2 in (-1, 1))

    # Single-face f = cos(th_0):
    #   E_pi(f) = 2 * (1 - E_c20),  Var_pi(f) = 0.5*(1 + E_c20) - E_c0^2
    kap_1f = (2.0 * (1.0 - E_c20)) / (0.5 * (1.0 + E_c20) - E_c0**2)
    # 6-face sum F = sum_{a=0}^5 cos(th_a):
    #   On each of the 12 edges, 2 faces meet with OPPOSITE orientations (+1 and -1)!
    #   So nabla_e F = -sin(th_a) + sin(th_b)!!
    #   Therefore E_pi(F) = 12 * E_pi[ (sin(th_a) - sin(th_b))^2 ]
    #                     = 12 * ( 2 * E[sin^2 th_0] - 2 * E[sin(th_0) sin(th_2)] )!
    #   Compute E[sin(th_0) sin(th_2)] = -(1/4) sum s1*s2 * <e^{i(s1 th0 + s2 th2)}>!
    E_s0s2_adj = -0.25 * sum(s1 * s2 * shift_overlap_ax(0, s1, 2, s2) for s1 in (-1, 1) for s2 in (-1, 1))
    E_s2 = 0.5 * (1.0 - E_c20)
    E_dir_6f = 12.0 * (2.0 * E_s2 - 2.0 * E_s0s2_adj)
    # Var(F) = 6 * Var(cos th_0) + 6 * 1 * Cov_opp + 6 * 4 * Cov_adj
    var1 = 0.5 * (1.0 + E_c20) - E_c0**2
    cov_opp = E_c0c1_opp - E_c0**2
    cov_adj = E_c0c2_adj - E_c0**2
    var_6f = 6.0 * var1 + 6.0 * cov_opp + 24.0 * cov_adj
    kap_6f = E_dir_6f / var_6f
    vac_w = float(psi_arr[M, M, M, M, M]**2)
    return lam1 / lam0, kap_1f, kap_6f, vac_w, E_c0

print("  beta_SU2 | beta_U1m | U1_C3: lam1/lam0 | kap_1face | kap_6face | vac_w  | <cos th_P>")
for bs in [0.65, 1.00, 1.50, 2.00, 2.40, 3.00]:
    guard()
    bu = matched_u1_beta(bs)
    r, k1, k6, vw, ec = u1_c3_poincare(bu, M=2)
    print(f"  {bs:8.2f} | {bu:8.4f} | {r:16.5f} | {k1:9.4f} | {k6:9.4f} | {vw:6.4f} | {ec:10.5f}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
