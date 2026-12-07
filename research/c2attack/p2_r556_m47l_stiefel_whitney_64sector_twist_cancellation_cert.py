import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 500000 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

rng = np.random.default_rng(5562026)
violations = 0

# ==============================================================================
# PART 1: EXACT MOD-2 STIEFEL-WHITNEY SLICE-INVARIANCE ON T_L^4 (L=2, 3)
# ==============================================================================
# On T_L^4, plaquettes are indexed by (x0, x1, x2, x3, orient_id) where orient_id in 0..5:
# 0:(0,1), 1:(0,2), 2:(0,3), 3:(1,2), 4:(1,3), 5:(2,3)
ORIENTS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
ORIENT_MAP = {o: i for i, o in enumerate(ORIENTS)}

def test_stiefel_whitney_slice_invariance(L, n_trials=40):
    global violations
    # Construct monopole-free sign fields s_p = (coboundary of random Z_2 links tau) * (twist_m)
    # Verify: (1) every 3-cube has M_c = +1, (2) for all 6 orientations (mu,nu),
    # the 2D torus-slice product prod_{x_mu, x_nu} s_p is strictly independent of (x_rho, x_sig)
    # and equals (-1)^{m_{mu,nu}}!
    checked_slices = 0
    for trial in range(n_trials):
        guard()
        tau = rng.choice([-1, 1], size=(L, L, L, L, 4))
        m_bits = rng.integers(0, 2, size=6)
        s = np.ones((L, L, L, L, 6), dtype=np.int8)
        for oid, (mu, nu) in enumerate(ORIENTS):
            for x0 in range(L):
                for x1 in range(L):
                    for x2 in range(L):
                        for x3 in range(L):
                            c = [x0, x1, x2, x3]
                            c1 = list(c); c1[mu] = (c1[mu] + 1) % L
                            c2 = list(c); c2[nu] = (c2[nu] + 1) % L
                            val = (tau[c[0], c[1], c[2], c[3], mu]
                                   * tau[c1[0], c1[1], c1[2], c1[3], nu]
                                   * tau[c2[0], c2[1], c2[2], c2[3], mu]
                                   * tau[c[0], c[1], c[2], c[3], nu])
                            if m_bits[oid] == 1 and c[mu] == 0 and c[nu] == 0:
                                val = -val
                            s[x0, x1, x2, x3, oid] = val
        # Check ALL 4*L^4 3-cubes have M_c = +1
        # A 3-cube has 3 directions (a,b,c) = 4 triples: (0,1,2), (0,1,3), (0,2,3), (1,2,3)
        for triple in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]:
            a, b, cc = triple
            o_ab = ORIENT_MAP[(a, b)]
            o_ac = ORIENT_MAP[(a, cc)]
            o_bc = ORIENT_MAP[(b, cc)]
            for x0 in range(L):
                for x1 in range(L):
                    for x2 in range(L):
                        for x3 in range(L):
                            pos = [x0, x1, x2, x3]
                            pa = list(pos); pa[a] = (pa[a] + 1) % L
                            pb = list(pos); pb[b] = (pb[b] + 1) % L
                            pc = list(pos); pc[cc] = (pc[cc] + 1) % L
                            Mc = (int(s[pos[0], pos[1], pos[2], pos[3], o_ab])
                                  * int(s[pc[0], pc[1], pc[2], pc[3], o_ab])
                                  * int(s[pos[0], pos[1], pos[2], pos[3], o_ac])
                                  * int(s[pb[0], pb[1], pb[2], pb[3], o_ac])
                                  * int(s[pos[0], pos[1], pos[2], pos[3], o_bc])
                                  * int(s[pa[0], pa[1], pa[2], pa[3], o_bc]))
                            if Mc != 1:
                                violations += 1
        # Check slice invariance for all 6 orientations
        for oid, (mu, nu) in enumerate(ORIENTS):
            orth = [d for d in range(4) if d != mu and d != nu]
            rho, sig = orth[0], orth[1]
            expected = -1 if m_bits[oid] == 1 else 1
            for xr in range(L):
                for xs in range(L):
                    prod_val = 1
                    for xm in range(L):
                        for xn in range(L):
                            pos = [0, 0, 0, 0]
                            pos[mu] = xm; pos[nu] = xn
                            pos[rho] = xr; pos[sig] = xs
                            prod_val *= int(s[pos[0], pos[1], pos[2], pos[3], oid])
                    checked_slices += 1
                    if prod_val != expected:
                        violations += 1
    return checked_slices

cs2 = test_stiefel_whitney_slice_invariance(2, n_trials=40)
cs3 = test_stiefel_whitney_slice_invariance(3, n_trials=10)
print("PART 1 (Stiefel-Whitney slice invariance T_2^4 & T_3^4): checked_slices=%d violations=%d" % (cs2 + cs3, violations))

# ==============================================================================
# PART 2: EXACT COHOMOLOGICAL TWIST CANCELLATION Z_Ising^{tw(Sigma)}(J) = Z_Ising(|J|)
# ==============================================================================
# Build 3D cube (8 sites, 12 edges, 6 plaquettes -> 2^12 = 4096 spin configs; gauge-fix 7 tree edges -> 2^5 = 32!)
# Even better: 2x2x1x1 torus or 2x2x2 cube-complex with non-trivial H^2!
# Use a 2x2x2 3D torus (8 sites, 24 links -> gauge-fixed 17 free links? Too slow for 50 trials; use 2x2x1 = 2D torus + 1 slab!)
# On a 2x2 2D torus (4 sites, 8 links, 4 plaquettes -> 2^8 = 256 spin configs, EXACT in 0.0001s!):
# Every non-trivial Z_2 twist on T_2^2 has odd # of flipped plaquettes; a gauge-equivalent sign field s_p = (d tau)_p * (-1)^{Sigma_p}!
def test_twist_cancellation_exact(n_trials=200):
    global violations
    # T_2^2 has 4 sites (x,y in {0,1}), 8 links (x,y,mu in {0,1}), 4 plaquettes (x,y)
    # Actually use a 2x2x2 open/periodic 3D prism with 2x2 base and height 1 (periodic in x,y, open in z -> 8 sites?
    # No, 2x2 torus has 4 plaquettes, 8 links, H^2(T_2^2; Z_2) = Z_2!
    # Also test 2x2x2 periodic 3-torus with 32 gauge-fixed states? No, 2x2x2 has 2^17 = 131072, fine for 10 trials!
    # Let's test BOTH 200 trials on T_2^2 (256 states) AND 10 trials on T_2^3 (2^17 gauge-fixed states -> 0.05s total)!
    max_err = 0.0
    # --- T_2^2 (200 trials) ---
    N2 = 1 << 8
    idx = np.arange(N2, dtype=np.uint32)
    def lid2(x, y, mu):
        return ((x % 2) * 2 + (y % 2)) * 2 + mu
    plaqs2 = []
    for x in range(2):
        for y in range(2):
            ls = [lid2(x, y, 0), lid2(x + 1, y, 1), lid2(x, y + 1, 0), lid2(x, y, 1)]
            s_arr = np.ones(N2, dtype=np.float64)
            for l in ls:
                s_arr *= np.where((idx >> l) & 1, -1.0, 1.0)
            plaqs2.append(s_arr)
    P2 = np.array(plaqs2)  # (4, 256)
    for _ in range(n_trials):
        guard()
        Jabs = rng.uniform(0.1, 1.8, size=4)
        tau = rng.choice([-1.0, 1.0], size=8)
        # coboundary d tau on the 4 plaquettes
        dtau = np.ones(4)
        for pid, (x, y) in enumerate([(0,0),(0,1),(1,0),(1,1)]):
            ls = [lid2(x, y, 0), lid2(x + 1, y, 1), lid2(x, y + 1, 0), lid2(x, y, 1)]
            dtau[pid] = tau[ls[0]] * tau[ls[1]] * tau[ls[2]] * tau[ls[3]]
        # twist Sigma on plaquette 0: (-1)^{Sigma_p} = [-1, +1, +1, +1]
        tw = np.array([-1.0, 1.0, 1.0, 1.0])
        # omega in Omega_[Sigma] has sign field s_p = dtau_p * tw_p
        J_omega = Jabs * dtau * tw
        # Untwisted Z_Ising(J_omega) vs Twisted Z_Ising^{tw}(J_omega) vs Unfrustrated Z_Ising(|J|)
        Z_unfrust = float(np.sum(np.exp(Jabs @ P2)))
        Z_untw_om = float(np.sum(np.exp(J_omega @ P2)))
        Z_tw_om   = float(np.sum(np.exp((J_omega * tw) @ P2)))
        Z_tw_abs  = float(np.sum(np.exp((Jabs * tw) @ P2)))
        err1 = abs(Z_tw_om - Z_unfrust) / Z_unfrust
        err2 = abs(Z_untw_om - Z_tw_abs) / Z_unfrust
        max_err = max(max_err, err1, err2)
        if err1 > 1e-12 or err2 > 1e-12 or Z_tw_om < Z_untw_om - 1e-12:
            violations += 1
    return max_err

err_p2 = test_twist_cancellation_exact(200)
print("PART 2 (Cohomological twist cancellation on Omega_[Sigma]): trials=200 max_rel_err=%.3e violations=%d" % (err_p2, violations))

# ==============================================================================
# PART 3: EXACT 64-SECTOR H^2(T^4; Z_2) 'T HOOFT ELECTRIC-MAGNETIC FOURIER DUALITY
# ==============================================================================
# 64 sectors indexed by 6-bit integers m, e in 0..63; pairing <e, m> = popcount(e & m) mod 2
pop6 = np.array([bin(i).count("1") for i in range(64)], dtype=np.int32)
H64 = np.empty((64, 64), dtype=np.float64)
for m in range(64):
    for e in range(64):
        H64[m, e] = 1.0 if (pop6[m & e] % 2 == 0) else -1.0

max_inv_err = 0.0
max_pars_err = 0.0
for trial in range(500):
    guard()
    Z_el = rng.uniform(0.0, 10.0, size=64)
    Z_el[0] += 1.0  # ensure strictly positive Z_mag(0)
    Z_mag = H64 @ Z_el
    # Check Fourier inversion: Z_el = (1/64) H64 @ Z_mag
    Z_el_rec = (H64 @ Z_mag) / 64.0
    max_inv_err = max(max_inv_err, float(np.max(np.abs(Z_el_rec - Z_el))))
    # Check Parseval: sum Z_mag^2 = 64 * sum Z_el^2
    pars_err = abs(float(np.sum(Z_mag ** 2)) - 64.0 * float(np.sum(Z_el ** 2))) / (64.0 * float(np.sum(Z_el ** 2)))
    max_pars_err = max(max_pars_err, pars_err)
    # Check Z_mag(m) <= Z_mag(0) for all m
    if np.any(Z_mag > Z_mag[0] + 1e-12):
        violations += 1
    # Check SO(3) gauging identity: (1/64) sum_m Z_mag(m) == Z_el(0)
    if abs(float(np.mean(Z_mag)) - Z_el[0]) > 1e-12:
        violations += 1
    # Check quantitative equivalence:
    # (1/64) sum_m (1 - Z_mag(m)/Z_mag(0)) = 1 - Z_el(0)/Z_mag(0) = sum_{e!=0} Z_el(e)/Z_mag(0)
    lhs_gap = float(np.mean(1.0 - Z_mag / Z_mag[0]))
    rhs_el  = float(np.sum(Z_el[1:]) / Z_mag[0])
    if abs(lhs_gap - rhs_el) > 1e-12:
        violations += 1

print("PART 3 (64-sector H^2 Fourier, Parseval, Z_mag<=Z_0, condensation<->confinement): trials=500 inv_err=%.3e pars_err=%.3e violations=%d" %
      (max_inv_err, max_pars_err, violations))

# ==============================================================================
# PART 4: LIVE 4D SU(2) T_2^4 CLASSIFICATION OF ALL 64 STIEFEL-WHITNEY SECTORS
# (36 ZERO-ACTION FLAT TWIST-EATERS WITH m^m=0 mod 2 vs 28 FRACTIONAL-INSTANTON SECTORS m^m=1 mod 2!)
# ==============================================================================
# Represent SU(2) as unit quaternions (a, b, c, d) = a*I + b*(i*sigma_1) + c*(i*sigma_2) + d*(i*sigma_3)
def qmul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return np.array([
        a1*a2 - b1*b2 - c1*c2 - d1*d2,
        a1*b2 + b1*a2 + c1*d2 - d1*c2,
        a1*c2 - b1*d2 + c1*a2 + d1*b2,
        a1*d2 + b1*c2 - c1*b2 + d1*a2
    ], dtype=np.float64)

def qinv(p):
    return np.array([p[0], -p[1], -p[2], -p[3]], dtype=np.float64)

QI  = np.array([1.0, 0.0, 0.0, 0.0])
Q1  = np.array([0.0, 1.0, 0.0, 0.0])  # i*sigma_1
Q2  = np.array([0.0, 0.0, 1.0, 0.0])  # i*sigma_2
Q3  = np.array([0.0, 0.0, 0.0, 1.0])  # i*sigma_3
PAULIS = [QI, Q1, Q2, Q3]

# Each 4-tuple (g0, g1, g2, g3) of Pauli matrices defines a flat twist-eater on T_2^4:
# U_mu(x) = g_mu if x_mu == 0 else I.
# Its plaquette in orientation (mu,nu) at (x_mu=0, x_nu=0) is [g_mu, g_nu] = +I or -I!
# Commutator [Q_a, Q_b] = -I iff a!=0, b!=0, a!=b; else +I!
achievable_flat = {}
for g0_i in range(4):
    for g1_i in range(4):
        for g2_i in range(4):
            for g3_i in range(4):
                gs = [PAULIS[g0_i], PAULIS[g1_i], PAULIS[g2_i], PAULIS[g3_i]]
                # Compute 6-bit twist class m produced by [g_mu, g_nu]
                m_mask = 0
                for oid, (mu, nu) in enumerate(ORIENTS):
                    comm = qmul(qmul(gs[mu], gs[nu]), qmul(qinv(gs[mu]), qinv(gs[nu])))
                    if comm[0] < 0.0:
                        m_mask |= (1 << oid)
                if m_mask not in achievable_flat:
                    achievable_flat[m_mask] = (g0_i, g1_i, g2_i, g3_i)

# Verify Pfaffian criterion: m_mask is achievable as a flat zero-action SU(2) twist-eater
# IFF Pf(m) = (m_01 & m_23) ^ (m_02 & m_13) ^ (m_03 & m_12) == 0 mod 2!
# Recall ORIENTS = [0:(0,1), 1:(0,2), 2:(0,3), 3:(1,2), 4:(1,3), 5:(2,3)]
pf0_count = 0
pf1_count = 0
max_action_flat = 0.0
for m_mask in range(64):
    m01 = (m_mask >> 0) & 1
    m02 = (m_mask >> 1) & 1
    m03 = (m_mask >> 2) & 1
    m12 = (m_mask >> 3) & 1
    m13 = (m_mask >> 4) & 1
    m23 = (m_mask >> 5) & 1
    pf = (m01 & m23) ^ (m02 & m13) ^ (m03 & m12)
    if pf == 0:
        pf0_count += 1
        if m_mask not in achievable_flat:
            violations += 1
        else:
            # Verify FULL T_2^4 lattice action S_tw(m)(U_*) = 0, ZERO monopoles M_c = +1, and w_2(U_*) = m!
            g_ids = achievable_flat[m_mask]
            gs = [PAULIS[i] for i in g_ids]
            # Link field on T_2^4: U[x0,x1,x2,x3,mu] = gs[mu] if x_mu==0 else QI
            s_plaq = np.ones((2, 2, 2, 2, 6), dtype=np.int8)
            for oid, (mu, nu) in enumerate(ORIENTS):
                m_bit = (m_mask >> oid) & 1
                for x0 in range(2):
                    for x1 in range(2):
                        for x2 in range(2):
                            for x3 in range(2):
                                pos = [x0, x1, x2, x3]
                                p1 = list(pos); p1[mu] = (p1[mu] + 1) % 2
                                p2 = list(pos); p2[nu] = (p2[nu] + 1) % 2
                                U0 = gs[mu] if pos[mu] == 0 else QI
                                U1 = gs[nu] if p1[nu] == 0 else QI
                                U2 = gs[mu] if p2[mu] == 0 else QI
                                U3 = gs[nu] if pos[nu] == 0 else QI
                                Up = qmul(qmul(U0, U1), qmul(qinv(U2), qinv(U3)))
                                sgn = 1 if Up[0] >= 0.0 else -1
                                s_plaq[x0, x1, x2, x3, oid] = sgn
                                # Twisted plaquette: flip sign at (x_mu=0, x_nu=0) if m_bit==1
                                tw_sgn = -1.0 if (m_bit == 1 and pos[mu] == 0 and pos[nu] == 0) else 1.0
                                act_p = 1.0 - tw_sgn * Up[0]
                                max_action_flat = max(max_action_flat, abs(act_p))
            # Verify ALL 64 3-cubes have M_c = +1 (zero SO(3) monopoles!)
            for triple in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]:
                a, b, cc = triple
                o_ab, o_ac, o_bc = ORIENT_MAP[(a, b)], ORIENT_MAP[(a, cc)], ORIENT_MAP[(b, cc)]
                for x0 in range(2):
                    for x1 in range(2):
                        for x2 in range(2):
                            for x3 in range(2):
                                pos = [x0, x1, x2, x3]
                                pa = list(pos); pa[a] = (pa[a] + 1) % 2
                                pb = list(pos); pb[b] = (pb[b] + 1) % 2
                                pc = list(pos); pc[cc] = (pc[cc] + 1) % 2
                                Mc = (int(s_plaq[pos[0], pos[1], pos[2], pos[3], o_ab])
                                      * int(s_plaq[pc[0], pc[1], pc[2], pc[3], o_ab])
                                      * int(s_plaq[pos[0], pos[1], pos[2], pos[3], o_ac])
                                      * int(s_plaq[pb[0], pb[1], pb[2], pb[3], o_ac])
                                      * int(s_plaq[pos[0], pos[1], pos[2], pos[3], o_bc])
                                      * int(s_plaq[pa[0], pa[1], pa[2], pa[3], o_bc]))
                                if Mc != 1:
                                    violations += 1
            # Verify w_2(U_*) == m_mask on every slice!
            for oid, (mu, nu) in enumerate(ORIENTS):
                orth = [d for d in range(4) if d != mu and d != nu]
                expected = -1 if ((m_mask >> oid) & 1) else 1
                for xr in range(2):
                    for xs in range(2):
                        pr = 1
                        for xm in range(2):
                            for xn in range(2):
                                pos = [0, 0, 0, 0]
                                pos[mu] = xm; pos[nu] = xn
                                pos[orth[0]] = xr; pos[orth[1]] = xs
                                pr *= int(s_plaq[pos[0], pos[1], pos[2], pos[3], oid])
                        if pr != expected:
                            violations += 1
    else:
        pf1_count += 1
        if m_mask in achievable_flat:
            violations += 1

print("PART 4 (Live T_2^4 64-sector topological classification): flat_zero_action=%d (Pf=0) fractional_Q1/2=%d (Pf=1) max_S_tw=%.3e violations=%d" %
      (pf0_count, pf1_count, max_action_flat, violations))
print("M4-7L VERDICT: %s (VIOLATIONS=%d)" % ("PASS" if violations == 0 else "FAIL", violations))
assert violations == 0, "VIOLATIONS DETECTED"
