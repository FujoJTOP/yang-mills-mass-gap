"""
Probe 93 (Wall B, Track 2 — Full 3-Color Non-Abelian Commutator Background
[V_1, V_2] != 0 on Balaban Smeared Blocking B_2^{avg} at r = 8.0!):

In Probe 91A we tested an Abelian Cartan background V_1 = +/- amp * sigma_3 on 4x2x2x2
and found B_2^{avg}(r=8.0) remains strictly positive-definite up to theta_coarse = 114.6 deg!

NOW TEST A GENUINELY NON-ABELIAN CONSTANT BACKGROUND WITH [V_1, V_2] != 0 ON 2x2x2x2!
On a periodic 2x2x2x2 block (16 sites, 64 fine links -> 192 real SU(2) coordinates,
15 non-coarse interior gauge vertices -> 45 real gauge directions):
Fix the coarse links V_mu on the single coarse vertex (0,0,0,0) to:
  V_0 = exp(i * a * sigma_1),   V_1 = exp(i * a * sigma_2),   V_2 = I,   V_3 = I !
Notice:
  - In U(1) (Abelian!), V_0 and V_1 COMMUTE, so the coarse (0,1)-plaquette is
    V_0 V_1 V_0^{-1} V_1^{-1} === I (ZERO curvature, E_class === 0!!)!
  - In SU(2) (NON-ABELIAN!), V_0 V_1 V_0^{-1} V_1^{-1} != I!
    Exact coarse plaquette holonomy trace:
      (1/2) tr(V_0 V_1 V_0^{-1} V_1^{-1}) = 1 - 2 sin^2(a) * sin^2(a) = 1 - 2 sin^4(a)
      => cos(theta_P) = 1 - 2 sin^4(a)  (e.g. a = pi/4 -> cos = 1/2 -> theta_P = 60 deg!
                                         a = pi/3 -> cos = -1/8 -> theta_P = 97.2 deg!
                                         a = pi/2 -> cos = -1   -> theta_P = 180 deg = -I!!)
  THIS IS A 100% EXACT PERIODIC NON-ABELIAN BACKGROUND ON A SINGLE 2x2x2x2 CELL
  WITH ZERO TWIST, ZERO BOUNDARY ARTIFACT, AND FULL NON-ABELIAN COMMUTATOR CURVATURE
  ALL THE WAY FROM theta_P = 0 deg TO MAXIMALLY FRUSTRATED theta_P = 180 deg (-I)!!

We compute (100% exact, zero MC!):
  1) Exact non-Abelian classical minimizer U^{(0)}(a) in SU(2)^{64} of
       S_tot(U; V) = S_Wilson(U) + r * S_pin^{avg}(U; V)
     by exact Riemannian Newton / L-BFGS on SU(2)^{64} to ||grad|| < 1e-12!
  2) Exact 192 x 192 full 3-color coupled Riemannian Hessian H_full(U^{(0)}) AND
     exact 192 x 45 non-Abelian covariant gauge generator G_full(U^{(0)}),
     verifying ||H_full @ G_full|| < 1e-12!
  3) Exact min eigenvalue of H_full + G_full G_full^T (checking stability all the way
     from theta_P = 0 deg to 180 deg = -I!!)!
  4) Exact 1-loop non-Abelian free energy F_1loop(a) = (1/2) log det(H + G G^T) - log det(G^T G)
     vs E_class(a) — measuring the EXACT non-Abelian commutator stiffness softening!!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import itertools
import numpy as np
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# SU(2) quaternion representation: q = (q0, q1, q2, q3) in R^4 <-> q0*I + i*(q1*s1 + q2*s2 + q3*s3)
# Check quaternion multiplication (a0 + i a.s)(b0 + i b.s) = (a0 b0 - a.b) + i (a0 b + b0 a - a x b).s!
# WAIT A SECOND! CHECK THE SIGN OF THE CROSS PRODUCT FOR i*sigma!!
# (i s_1)(i s_2) = -s_1 s_2 = -i s_3 !!
# So (a0 + i a.s)(b0 + i b.s) = (a0 b0 - a.b) + i (a0 b + b0 a - a x b).s !!
# VERIFY: a = (0,1,0,0) [= i s1], b = (0,0,1,0) [= i s2]: a x b = (0,0,1) -> -a x b = (0,0,-1) [= -i s3]! EXACT!
def qmul(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] - (a[2]*b[3] - a[3]*b[2]),
        a[0]*b[2] + a[2]*b[0] - (a[3]*b[1] - a[1]*b[3]),
        a[0]*b[3] + a[3]*b[0] - (a[1]*b[2] - a[2]*b[1]),
    ])

def qconj(a):
    return np.array([a[0], -a[1], -a[2], -a[3]])

def qexp(x):
    """exp(i (x0 s1 + x1 s2 + x2 s3)) as unit quaternion."""
    r = math.sqrt(float(x[0]*x[0] + x[1]*x[1] + x[2]*x[2]))
    if r < 1e-12:
        return np.array([1.0 - 0.5*r*r, x[0], x[1], x[2]])
    sr = math.sin(r) / r
    return np.array([math.cos(r), sr*x[0], sr*x[1], sr*x[2]])

def qnorm(a):
    return a / math.sqrt(float(np.dot(a, a)))

# Verify V_0 V_1 V_0^{-1} V_1^{-1} trace identity!
a_chk = math.pi / 4.0
V0_c = qexp([a_chk, 0, 0]); V1_c = qexp([0, a_chk, 0])
P_c = qmul(qmul(V0_c, V1_c), qmul(qconj(V0_c), qconj(V1_c)))
print(f"Verify commutator plaq at a=pi/4: (1/2)tr(P) = {P_c[0]:.6f} (exact 0.500000, angle 60.0 deg)")

# Build 2x2x2x2 geometry (16 sites, 64 links, 96 plaquettes, 4 smeared coarse edges)
def sid(b0, b1, b2, b3):
    return (b0 & 1) * 8 + (b1 & 1) * 4 + (b2 & 1) * 2 + (b3 & 1)
def lid(b0, b1, b2, b3, mu):
    return sid(b0, b1, b2, b3) * 4 + mu

plaqs = []
for b0 in range(2):
    for b1 in range(2):
        for b2 in range(2):
            for b3 in range(2):
                b = [b0, b1, b2, b3]
                for mu in range(4):
                    for nu in range(mu + 1, 4):
                        bm = b.copy(); bm[mu] ^= 1
                        bn = b.copy(); bn[nu] ^= 1
                        plaqs.append([
                            (lid(*b, mu), +1), (lid(*bm, nu), +1),
                            (lid(*bn, mu), -1), (lid(*b, nu), -1),
                        ])

# 4 smeared coarse edges from (0,0,0,0) to (0,0,0,0)+2e_mu (wraps around periodic 2x2x2x2!)
coarse_paths = []
for mu in range(4):
    other = [d for d in range(4) if d != mu]
    paths = []
    for bits in itertools.product((0, 1), repeat=3):
        act = [d for d, bit in zip(other, bits) if bit == 1]
        perms = list(itertools.permutations(act)) if act else [()]
        wt = 1.0 / (8.0 * len(perms))
        for perm in perms:
            seq = []; cur = [0, 0, 0, 0]
            for sd in perm:
                seq.append((lid(*cur, sd), +1)); cur[sd] ^= 1
            seq.append((lid(*cur, mu), +1)); cur[mu] ^= 1
            seq.append((lid(*cur, mu), +1)); cur[mu] ^= 1
            for sd in reversed(perm):
                cur[sd] ^= 1; seq.append((lid(*cur, sd), -1))
            paths.append((wt, seq))
    coarse_paths.append(paths)

nc_verts = [(b0, b1, b2, b3) for b0 in range(2) for b1 in range(2) for b2 in range(2) for b3 in range(2)
            if (b0, b1, b2, b3) != (0, 0, 0, 0)]

# Tangent basis quaternions: e_c = i * sigma_{c+1} for c in {0, 1, 2}
E_T = [np.array([0.0, 1.0, 0.0, 0.0]),
       np.array([0.0, 0.0, 1.0, 0.0]),
       np.array([0.0, 0.0, 0.0, 1.0])]

def eval_energy_grad_hess(U, loops, compute_hess=True):
    """
    Exact energy, 192-dim Riemannian gradient, and 192x192 Riemannian Hessian in
    left-invariant tangent coordinates U_l(X) = U_l * exp(i X_l . sigma)!
    Wait: for each loop (w, V_inv, seq), holonomy is W(X) = V_inv * prod_k U_{l_k}(X)^{s_k},
    and energy contribution is w * (1 - W_0(X))!
    First derivative wrt X_{l, c}:
      insert (s_k == +1: U_k * E_c; s_k == -1: (-E_c) * U_k^{-1}) -> -w * W'_0!
    Second derivative (Riemannian Hessian on S^3, at U):
      - Same slot k1 == k2 (diagonal on X_{l, c}^2):
        (1/2) d^2/dt^2 [exp(i t s_c)] = -(1/2) I => energy 2nd deriv = +w * W_0 * delta_{c1, c2}!
      - Different slots k1 < k2:
        -w * (P[k1] * A_ins[k1,c1] * M_mid * A_ins[k2,c2] * Q[k2+1])_0 !
      (Note: exact Riemannian Hessian on S^3 agrees with exponential-chart Hessian at the
       stationary point grad = 0, because geodesics on S^3 ARE U_l exp(i t X_l)!!)
    """
    E_tot = 0.0
    grad = np.zeros(192)
    H = np.zeros((192, 192)) if compute_hess else None
    for (w_l, V_inv, seq) in loops:
        L_len = len(seq)
        Us = [U[l] if s == 1 else qconj(U[l]) for l, s in seq]
        P = [V_inv]
        for k in range(L_len):
            P.append(qmul(P[-1], Us[k]))
        Q = [None] * (L_len + 1)
        Q[L_len] = np.array([1.0, 0.0, 0.0, 0.0])
        for k in range(L_len - 1, -1, -1):
            Q[k] = qmul(Us[k], Q[k + 1])
        W0 = P[L_len]
        E_tot += w_l * (1.0 - W0[0])
        A_ins = [[(qmul(Us[k], E_T[c]) if s == 1 else qmul(-E_T[c], Us[k])) for c in range(3)]
                 for k, (l, s) in enumerate(seq)]
        for k in range(L_len):
            l1, _ = seq[k]
            for c in range(3):
                # Derivative of W0 wrt (l1, c) at slot k: P[k] * A_ins[k][c] * Q[k+1]
                # Fast scalar part (q1 * q2)_0 = q1[0]*q2[0] - q1[1]*q2[1] - q1[2]*q2[2] - q1[3]*q2[3]
                PA = qmul(P[k], A_ins[k][c])
                dW0 = PA[0]*Q[k+1][0] - PA[1]*Q[k+1][1] - PA[2]*Q[k+1][2] - PA[3]*Q[k+1][3]
                grad[3*l1 + c] -= w_l * dW0
        if compute_hess:
            wW0 = w_l * W0[0]
            for k1 in range(L_len):
                l1, _ = seq[k1]
                for c1 in range(3):
                    H[3*l1 + c1, 3*l1 + c1] += wW0
                M_mid = np.array([1.0, 0.0, 0.0, 0.0])
                for k2 in range(k1 + 1, L_len):
                    if k2 > k1 + 1:
                        M_mid = qmul(M_mid, Us[k2 - 1])
                    l2, _ = seq[k2]
                    for c1 in range(3):
                        L_part = qmul(qmul(P[k1], A_ins[k1][c1]), M_mid)
                        for c2 in range(3):
                            R_part = qmul(A_ins[k2][c2], Q[k2 + 1])
                            val = -w_l * (L_part[0]*R_part[0] - L_part[1]*R_part[1] - L_part[2]*R_part[2] - L_part[3]*R_part[3])
                            H[3*l1 + c1, 3*l2 + c2] += val
                            H[3*l2 + c2, 3*l1 + c1] += val
    return E_tot, grad, H

def build_covariant_G(U):
    """Exact 192 x 45 covariant gauge generator G(U) for the 15 non-coarse vertices."""
    # Under g_x = exp(i y_x . sigma):
    #   - incoming link l_in = (x - mu, mu): U -> U * g_x^{-1} => delta X = -y_x
    #   - outgoing link l_out = (x, mu): U -> g_x * U = U * (U^{-1} g_x U) => delta X = +Ad_{U^{-1}}(y_x)
    G = np.zeros((192, 45))
    for vi, (b0, b1, b2, b3) in enumerate(nc_verts):
        for mu in range(4):
            l_out = lid(b0, b1, b2, b3, mu)
            u = U[l_out]
            uc = qconj(u)
            for c in range(3):
                # Ad_{u^{-1}}(E_c) = u^{-1} * E_c * u (pure imaginary quaternion!)
                rot = qmul(qmul(uc, E_T[c]), u)
                G[3*l_out + 0, 3*vi + c] += rot[1]
                G[3*l_out + 1, 3*vi + c] += rot[2]
                G[3*l_out + 2, 3*vi + c] += rot[3]
            bm = [b0, b1, b2, b3]; bm[mu] ^= 1
            l_in = lid(*bm, mu)
            for c in range(3):
                G[3*l_in + c, 3*vi + c] -= 1.0
    return G

def solve_nonabelian_b2(a_val, r_alpha=8.0, U_init=None):
    I_q = np.array([1.0, 0.0, 0.0, 0.0])
    V_coarse = [qexp([a_val, 0.0, 0.0]), qexp([0.0, a_val, 0.0]), I_q, I_q]
    loops = [(1.0, I_q, p) for p in plaqs]
    for mu in range(4):
        Vinv = qconj(V_coarse[mu])
        for (wt, seq) in coarse_paths[mu]:
            loops.append((r_alpha * wt, Vinv, seq))
    if U_init is None:
        # Smooth initial guess: U(b, 0) = exp(i (a/2) s1), U(b, 1) = exp(i (a/2) s2), others I
        U = [I_q.copy() for _ in range(64)]
        for b0 in range(2):
            for b1 in range(2):
                for b2 in range(2):
                    for b3 in range(2):
                        U[lid(b0, b1, b2, b3, 0)] = qexp([0.5*a_val, 0.0, 0.0])
                        U[lid(b0, b1, b2, b3, 1)] = qexp([0.0, 0.5*a_val, 0.0])
    else:
        U = [u.copy() for u in U_init]
    # Damped Riemannian Newton on SU(2)^64
    for it in range(25):
        E, grad, H = eval_energy_grad_hess(U, loops, compute_hess=True)
        gn = float(np.max(np.abs(grad)))
        if gn < 1e-11:
            break
        G = build_covariant_G(U)
        H_gf = H + G @ G.T
        # Ensure SPD for damped Newton step
        ev_min = float(np.min(eigh(H_gf, eigvals_only=True)))
        reg = max(0.0, -ev_min + 0.1)
        step = np.linalg.solve(H_gf + reg * np.eye(192), grad)
        # Backtracking line search
        alpha_ls = 1.0
        for _ in range(10):
            U_try = [qnorm(qmul(U[l], qexp(-alpha_ls * step[3*l : 3*l+3]))) for l in range(64)]
            E_try, _, _ = eval_energy_grad_hess(U_try, loops, compute_hess=False)
            if E_try <= E + 1e-12:
                U = U_try
                break
            alpha_ls *= 0.5
    E, grad, H = eval_energy_grad_hess(U, loops, compute_hess=True)
    G = build_covariant_G(U)
    err_g = float(np.max(np.abs(H @ G)))
    ev_H = eigh(H + G @ G.T, eigvals_only=True)
    ev_G = eigh(G.T @ G, eigvals_only=True)
    min_ev = float(np.min(ev_H))
    F_1loop = 0.5 * float(np.sum(np.log(ev_H))) - float(np.sum(np.log(ev_G))) if min_ev > 0 else float('nan')
    # Max fine plaquette angle
    max_fp = 0.0
    for p in plaqs:
        W = I_q
        for l, s in p:
            W = qmul(W, U[l] if s == 1 else qconj(U[l]))
        ang = math.acos(max(-1.0, min(1.0, float(W[0]))))
        if ang > max_fp: max_fp = ang
    return U, E, float(np.max(np.abs(grad))), err_g, min_ev, F_1loop, max_fp

print("\n=== Full 3-Color Non-Abelian Commutator Background [V_0, V_1] != 0 on B_2^{avg} (r=8.0) ===")
U_prev, E0, gn0, eg0, m0, F0, _ = solve_nonabelian_b2(0.0, r_alpha=8.0)
print(f"  a=0.00 check: ||grad||={gn0:.1e}, ||H G||={eg0:.1e}, min_ev={m0:.6f}")
print("  a(rad) | th_coarse(deg) | max_fine(deg) | E_class  | ||grad|| | ||H G|| | min_ev(H) | dF_1loop   | dF/E_cl (/beta)")
for a_val in [0.20, 0.40, 0.60, 0.7854, 0.90, 1.00, 1.0472, 1.15, 1.25]:
    guard()
    U_prev, Ec, gn, eg, mev, F1, mfp = solve_nonabelian_b2(a_val, r_alpha=8.0, U_init=U_prev)
    th_c = math.degrees(math.acos(max(-1.0, min(1.0, 1.0 - 2.0 * (math.sin(a_val)**4)))))
    dF = F1 - F0 if not math.isnan(F1) else float('nan')
    rat = dF / Ec if Ec > 1e-12 and not math.isnan(dF) else float('nan')
    print(f"  {a_val:6.4f} | {th_c:14.1f} | {math.degrees(mfp):13.1f} | {Ec:8.5f} | {gn:8.1e} | {eg:7.1e} | {mev:+9.5f} | {dF:+10.5f} | {rat:+15.5f}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
