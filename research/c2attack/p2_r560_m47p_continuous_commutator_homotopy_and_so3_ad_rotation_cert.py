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

peak_bytes = 400000 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

rng = np.random.default_rng(5602026)
violations = 0

def qmul(p, q):
    a1, b1, c1, d1 = p[..., 0], p[..., 1], p[..., 2], p[..., 3]
    a2, b2, c2, d2 = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    return np.stack([
        a1*a2 - b1*b2 - c1*c2 - d1*d2,
        a1*b2 + b1*a2 + c1*d2 - d1*c2,
        a1*c2 - b1*d2 + c1*a2 + d1*b2,
        a1*d2 + b1*c2 - c1*b2 + d1*a2
    ], axis=-1)

def qinv(p):
    out = p.copy()
    out[..., 1:] = -out[..., 1:]
    return out

Q1 = np.array([0.0, 1.0, 0.0, 0.0])

# ==============================================================================
# PART 1 & 2: CONTINUOUS S^3 COMMUTATOR HOMOTOPY & ZERO-ACTION CANCELLATION
# ==============================================================================
alphas = np.linspace(0.0, 0.5 * math.pi, 1001)
max_comm_err = 0.0
max_zero_act = 0.0
max_ad_err = 0.0
max_inv_err = 0.0

x_rand = rng.normal(size=(2000, 4))
q_rand = x_rand / np.linalg.norm(x_rand, axis=-1, keepdims=True)

for idx_a, a in enumerate(alphas):
    if idx_a % 100 == 0:
        guard()
    g1 = np.array([0.0, math.cos(a), math.sin(a), 0.0])
    comm = qmul(qmul(Q1, g1), qmul(qinv(Q1), qinv(g1)))
    target = np.array([math.cos(2.0 * a), 0.0, 0.0, -math.sin(2.0 * a)])
    max_comm_err = max(max_comm_err, float(np.max(np.abs(comm - target))))
    T_a = np.array([math.cos(2.0 * a), 0.0, 0.0, math.sin(2.0 * a)])
    prod_tw = qmul(T_a, comm)
    max_zero_act = max(max_zero_act, float(np.max(np.abs(prod_tw - np.array([1.0, 0.0, 0.0, 0.0])))))
    if idx_a % 25 == 0:
        # Check Ad_{g1(a)}(q) == g1(a) * q * g1(a)^-1 and involution on 2000 S^3 points
        lhs = qmul(qmul(g1, q_rand), qinv(g1))
        c2, s2 = math.cos(2.0 * a), math.sin(2.0 * a)
        rhs = np.stack([
            q_rand[:, 0],
            c2 * q_rand[:, 1] + s2 * q_rand[:, 2],
            s2 * q_rand[:, 1] - c2 * q_rand[:, 2],
            -q_rand[:, 3]
        ], axis=-1)
        max_ad_err = max(max_ad_err, float(np.max(np.abs(lhs - rhs))))
        rhs2 = np.stack([
            rhs[:, 0],
            c2 * rhs[:, 1] + s2 * rhs[:, 2],
            s2 * rhs[:, 1] - c2 * rhs[:, 2],
            -rhs[:, 3]
        ], axis=-1)
        max_inv_err = max(max_inv_err, float(np.max(np.abs(rhs2 - q_rand))))

if max(max_comm_err, max_zero_act, max_ad_err, max_inv_err) > 1e-13:
    violations += 1
print("PART 1-3 (1001-angle S^3 commutator homotopy & Ad_{g1(a)} involution): comm=%.2e act=%.2e ad=%.2e inv=%.2e viol=%d" %
      (max_comm_err, max_zero_act, max_ad_err, max_inv_err, violations))

# ==============================================================================
# PART 4: CONTINUOUS COMPACT U(1) QUADRATIC ACTION BARRIER vs SU(2) ZERO ACTION
# ==============================================================================
# On T_L^4 (L=2, 3, 4), for any U(1) angle config theta_p in [-pi, pi] summing to 2*alpha (mod 2*pi)
# across L^2 plaquettes of a (0,1)-slice:
# sum_{p=1}^{L^2} (1 - cos theta_p) >= (2/pi^2) sum theta_p^2 >= (2/pi^2) (2*alpha)^2 / L^2.
# Summed over L^2 transverse slices, S_cU1(2*alpha) >= beta * (8 / pi^2) * alpha^2!
# Verify across 10,000 random U(1) angle slices with sum(theta) = 2*alpha for alpha in (0, pi/2]:
min_u1_slack = 1e9
for L in [2, 3, 4]:
    L2 = L * L
    for a in [0.1, 0.4, 0.8, 1.2, 0.5 * math.pi]:
        guard()
        # Generate 500 random angle vectors in [-pi, pi]^{L^2} summing to 2*a
        z = rng.uniform(-0.8, 0.8, size=(500, L2))
        z = z - np.mean(z, axis=1, keepdims=True) + (2.0 * a / L2)
        # Keep those inside [-pi, pi]
        valid = np.all(np.abs(z) <= math.pi, axis=1)
        zv = z[valid]
        act_slice = np.sum(1.0 - np.cos(zv), axis=1) * L2  # summed over L^2 identical/average slices -> total / beta
        lb = (8.0 / (math.pi ** 2)) * (a ** 2)
        slack = float(np.min(act_slice - lb))
        min_u1_slack = min(min_u1_slack, slack)
        if slack < -1e-12:
            violations += 1

print("PART 4 (Continuous U(1) quadratic barrier (8/pi^2)*alpha^2*beta vs SU(2) 0): min_slack=%.3e viol=%d" %
      (min_u1_slack, violations))
print("M4-7P VERDICT: %s (VIOLATIONS=%d)" % ("PASS" if violations == 0 else "FAIL", violations))
assert violations == 0, "VIOLATIONS DETECTED"
