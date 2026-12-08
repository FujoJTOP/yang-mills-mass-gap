import time
import math
import numpy as np

# Memory & time guard per AGENTS.md Sec 7
peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.3f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard():
    if time.time() - t0 > 150:
        print("TIME GUARD: aborting", flush=True)
        raise SystemExit(3)

# =========================================================================
# PART 1: EXACT VOL I HEAT-KERNEL phi_t(c) CHEBYSHEV APPROXIMATION ERRORS
# =========================================================================
def hk_phi(c, beta, j_max=40):
    t = 2.0 / beta
    c = np.asarray(c, dtype=float)
    U_p2 = np.zeros_like(c); U_p1 = np.ones_like(c)
    dU_p2 = np.zeros_like(c); dU_p1 = np.zeros_like(c)
    K = np.ones_like(c); dK = np.zeros_like(c)
    for k in range(1, 2*j_max + 1):
        n = k + 1
        w = n * math.exp(-t * (n*n - 1) / 4.0)
        if k == 1:
            U_c = 2.0 * c; dU_c = 2.0 * np.ones_like(c)
        else:
            U_c = 2.0 * c * U_p1 - U_p2
            dU_c = 2.0 * U_p1 + 2.0 * c * dU_p1 - dU_p2
        K += w * U_c; dK += w * dU_c
        U_p2, U_p1 = U_p1, U_c
        dU_p2, dU_p1 = dU_p1, dU_c
    return dK / K

print("=== VOL I HEAT-KERNEL phi_t(c) = d/dc log K_{2/beta}(c) CHEBYSHEV ERRORS ===", flush=True)
# Chebyshev nodes for exact projection + fine grid for L_inf error
n_ch = 128
th_ch = (np.arange(n_ch) + 0.5) * np.pi / n_ch
x_ch = np.cos(th_ch)
c_fine = np.linspace(-1.0, 1.0, 4001)
th_fine = np.arccos(c_fine)

for beta in [1.0, 1.5, 2.0, 2.5, 3.0, 5.0]:
    guard()
    y_ch = hk_phi(x_ch, beta)
    y_fine = hk_phi(c_fine, beta)
    # Chebyshev coefficients a_k = (2/n) sum y_ch cos(k * th_ch)
    coeffs = []
    for k in range(8):
        ak = (2.0 / n_ch) * np.sum(y_ch * np.cos(k * th_ch))
        if k == 0: ak *= 0.5
        coeffs.append(float(ak))
    errs = []
    approx = np.zeros_like(c_fine)
    for d in range(5):
        approx = approx + coeffs[d] * np.cos(d * th_fine)
        errs.append(float(np.max(np.abs(y_fine - approx))))
    # Also compute exact 1-plaquette <W(P)> for HK vs Wilson:
    # For HK 1-plaq: <W(P)> = (1/2) * <chi_{1/2}> = exp(-3/(2*beta)) * (2/2)? Wait:
    # K_t(g) = sum_j (2j+1) chi_j(g) e^{-t j(j+1)}, int K_t(g) dg = 1 (j=0 term),
    # int W(g) K_t(g) dg = (1/2) int chi_{1/2}(g) * 2 chi_{1/2}(g) e^{-3t/4} dg = e^{-3t/4} = e^{-3/(2*beta)}!
    w1_hk = math.exp(-1.5 / beta)
    print("  HK beta=%.1f | a0=%.4f a1=%.4f a2=%.4f | L_inf err d=0..4: [%.3f, %.3f, %.3f, %.3f, %.3f] | 1-plaq W=%.4f" % (
        beta, coeffs[0], coeffs[1], coeffs[2], errs[0], errs[1], errs[2], errs[3], errs[4], w1_hk
    ), flush=True)

# =========================================================================
# PART 2: EXACT 4D SU(2) COMMUTATOR LOOP W([P1, P2]) vs U(1) vs FREE MAXWELL
# =========================================================================
def qmul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 - a2*b3 + a3*b2,
        a0*b2 + a1*b3 + a2*b0 - a3*b1,
        a0*b3 - a1*b2 + a2*b1 + a3*b0,
    ], axis=-1)

def qinv(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]
    return out

def eval_loop_su2(U, word):
    L = U.shape[0]
    res = np.zeros((L, L, L, L, 4), dtype=float)
    res[..., 0] = 1.0
    shift = [0, 0, 0, 0]
    for s in word:
        ax = abs(s) - 1
        if s > 0:
            link = np.roll(U[..., ax, :], shift=[-c for c in shift], axis=(0,1,2,3))
            res = qmul(res, link); shift[ax] += 1
        else:
            shift[ax] -= 1
            link = np.roll(U[..., ax, :], shift=[-c for c in shift], axis=(0,1,2,3))
            res = qmul(res, qinv(link))
    return float(np.mean(res[..., 0]))

# Commutator loop [P12, P34] = P12 P34 P12^{-1} P34^{-1} (len 16, two orthogonal plaquettes sharing origin 0)
# Exact quaternion identity: W(A B A^{-1} B^{-1}) = 1 - 2 |vec(a) x vec(b)|^2!
# In U(1) and Free Maxwell and Ad-APBC Casimir free field: W([P12, P34]) == 1 IDENTICALLY!
# Check quaternion identity first:
rng = np.random.default_rng(7)
qa = rng.normal(size=4); qa /= np.linalg.norm(qa)
qb = rng.normal(size=4); qb /= np.linalg.norm(qb)
comm_q = qmul(qmul(qa, qb), qmul(qinv(qa), qinv(qb)))
cross_sq = float(np.sum(np.cross(qa[1:], qb[1:])**2))
print("\nQuaternion commutator identity check: W(ABA^-1B^-1) = %.12f vs 1 - 2|a x b|^2 = %.12f (diff=%.2e)" % (
    comm_q[0], 1.0 - 2.0*cross_sq, abs(comm_q[0] - (1.0 - 2.0*cross_sq))
), flush=True)
assert abs(comm_q[0] - (1.0 - 2.0*cross_sq)) < 1e-14

w_comm = (1, 2, -1, -2, 3, 4, -3, -4, 2, 1, -2, -1, 4, 3, -4, -3)
# Also [P12, P13] sharing edge +1 (len 16 -> reduces? Check: P12=(1,2,-1,-2), P13=(1,3,-1,-3), no adjacent cancel)
w_comm_edge = (1, 2, -1, -2, 1, 3, -1, -3, 2, 1, -2, -1, 3, 1, -3, -1)

print("\n=== 4D SU(2) COMMUTATOR LOOPS W([P12, P34]) & W([P12, P13]) (U(1)=Max=AdAPBC == 1.0000!) ===", flush=True)
L = 6
coords = np.indices((L, L, L, L))
parity = (coords[0] + coords[1] + coords[2] + coords[3]) % 2

for beta in [1.0, 1.5, 2.0, 2.5, 3.0]:
    guard()
    rng = np.random.default_rng(300 + int(10*beta))
    U = np.zeros((L, L, L, L, 4, 4), dtype=float); U[..., 0] = 1.0
    for sw in range(70):
        for mu in range(4):
            for par in (0, 1):
                mask = (parity == par)
                S = np.zeros((L, L, L, L, 4), dtype=float)
                for nu in range(4):
                    if nu == mu: continue
                    u1 = np.roll(U[..., nu, :], -1, axis=mu)
                    u2 = qinv(np.roll(U[..., mu, :], -1, axis=nu))
                    u3 = qinv(U[..., nu, :])
                    S += qmul(qmul(u1, u2), u3)
                    v1 = qinv(np.roll(np.roll(U[..., nu, :], -1, axis=mu), +1, axis=nu))
                    v2 = qinv(np.roll(U[..., mu, :], +1, axis=nu))
                    v3 = np.roll(U[..., nu, :], +1, axis=nu)
                    S += qmul(qmul(v1, v2), v3)
                Sm = S[mask]
                k = np.linalg.norm(Sm, axis=-1)
                V = qinv(Sm / np.where(k > 1e-12, k, 1.0)[:, None])
                a = beta * k
                n_pts = len(a)
                x0 = np.empty(n_pts); todo = np.ones(n_pts, dtype=bool)
                for _ in range(100):
                    idx = np.where(todo)[0]
                    if len(idx) == 0: break
                    ai = a[idx]; u_r = rng.uniform(size=len(idx))
                    e2a = np.exp(-2.0*ai)
                    xc = np.where(ai > 1e-6, 1.0 + np.log(1.0 - u_r*(1.0 - e2a))/np.where(ai > 1e-6, ai, 1.0), 2.0*u_r - 1.0)
                    xc = np.clip(xc, -1.0, 1.0)
                    acc = rng.uniform(size=len(idx)) <= np.sqrt(np.maximum(0.0, 1.0 - xc*xc))
                    x0[idx[acc]] = xc[acc]; todo[idx[acc]] = False
                v3 = rng.normal(size=(n_pts, 3)); v3 /= np.linalg.norm(v3, axis=-1, keepdims=True)
                s_ang = np.sqrt(np.maximum(0.0, 1.0 - x0*x0))
                U[..., mu, :][mask] = qmul(np.concatenate([x0[:, None], s_ang[:, None]*v3], axis=-1), V)
        if sw == 29:
            c1s, c2s = [], []
        if sw >= 30 and sw % 2 == 0:
            c1s.append(eval_loop_su2(U, w_comm))
            c2s.append(eval_loop_su2(U, w_comm_edge))
    # Compare 1 - W([P12, P34]) with O(1/beta^2) perturbative scaling!
    m1 = float(np.mean(c1s)); m2 = float(np.mean(c2s))
    # Perturbative prediction for 2 < |a x b|^2 > = 2 * (2/3) * <|a|^2> * <|b|^2> = (4/3) * (3/(2*beta))^2 = 3 / beta^2!
    pert_def = 3.0 / (beta ** 2)
    print("  SU2 beta=%.1f | W([P12,P34])=%+.4f (defect=%.4f, pert 3/b^2=%.4f) | W([P12,P13])=%+.4f (defect=%.4f)" % (
        beta, m1, 1.0 - m1, pert_def, m2, 1.0 - m2
    ), flush=True)

print("\nDONE in %.2fs" % (time.time() - t0), flush=True)
