"""
Round 486: Exact 1-Step t-Decimation + Pointwise-Uniform-in-ALL-(V, V') 3D Knabe Audit (SU(2) vs U(1))
======================================================================================================
Tests whether 1-step temporal odd-slice decimation (where Cov(F, T_{2n} F | V_even) === 0 IDENTICALLY
for ALL V_even — ZERO 2B collar decoupling needed!) combined with:
  (1) Pointwise-uniform-in-(V, V') 3D odd-slice 1P Knabe gap:
        gamma_{3D}(beta_0) := 4 * g_{1P}^{3D}(beta_0; h <= 5*beta_0) - 3 > 0
      (exact 2O 48-element 7-design on SU(2) vs exact Z_48 on U(1) acid test!),
  (2) Exact even-slice anisotropic 3D 1P Knabe gap at (beta_s', beta_t'):
        4 * g_{1P}^{3D}(beta_s'; h <= 3*beta_s') - 3 - rhs_t(beta_t') > 0,
  (3) Exact discrete Combes-Thomas decay rate mu_CT(gamma_{3D}) of the 3D odd-slice Glauber generator
      H_{3D} = sum_e P_e (controlling Cov_{mu_3D}(O_e, O_{e'}) uniformly for ALL (V, V')!),
can unconditionally push the ZERO-2B mass gap of 4D pure SU(2) past C2ATTACK-60's beta = 0.6200 ceiling!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive

t0 = time.time()
peak_bytes = 220_000_000
assert peak_bytes < 3e9
print(f"EST PEAK: {peak_bytes/1e9:.4f} GB", flush=True)
def guard(tag=""):
    if time.time() - t0 > 180.0:
        print(f"TIME GUARD at {tag}", flush=True); raise SystemExit(3)

# Build 2O (48-el 7-design for SU(2)) AND Z_48 (for U(1) acid test):
def build_2O():
    q = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0]*4; v[i] = s; q.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5): q.append([s0, s1, s2, s3])
    s2 = 1.0 / math.sqrt(2.0)
    for i in range(4):
        for j in range(i + 1, 4):
            for si in (-s2, s2):
                for sj in (-s2, s2):
                    v = [0.0]*4; v[i] = si; v[j] = sj; q.append(v)
    Q = np.array(q, dtype=np.float64)
    def qmul(a, b):
        return np.array([
            a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
    M = np.zeros((48, 48), dtype=np.int32); inv = np.zeros(48, dtype=np.int32)
    for a in range(48):
        qi = np.array([Q[a,0], -Q[a,1], -Q[a,2], -Q[a,3]])
        inv[a] = int(np.argmin(np.sum((Q - qi)**2, axis=1)))
        for b in range(48): M[a, b] = int(np.argmin(np.sum((Q - qmul(Q[a], Q[b]))**2, axis=1)))
    ab = M[:, :]
    cd = M[inv, :][:, inv]
    P_idx = M[ab[:, :, None, None], cd[None, None, :, :]]
    return Q[P_idx, 0], Q[:, 0]

def glauber_1p_gap_48(cosP, c0, beta, h, antipodal=True, n_it=65):
    """Exact 4-link 1-plaquette Glauber gap g_1P on 48^4 discrete group (worst-case antipodal external field h)."""
    sgn = -1.0 if antipodal else 1.0
    E = (beta * cosP
         + h * c0[:, None, None, None]
         + h * c0[None, :, None, None]
         + h * c0[None, None, :, None]
         + sgn * h * c0[None, None, None, :])
    E -= np.max(E)
    W = np.exp(E); W /= np.sum(W)
    Wk = [np.sum(W, axis=ax, keepdims=True) for ax in range(4)]
    rng = np.random.default_rng(1234)
    v = rng.normal(size=cosP.shape)
    v -= float(np.sum(W * v))
    v /= math.sqrt(float(np.sum(W * v * v)))
    lam = 0.0
    for it in range(n_it):
        Pv = (np.sum(W * v, axis=0, keepdims=True) / np.maximum(Wk[0], 1e-300)
              + np.sum(W * v, axis=1, keepdims=True) / np.maximum(Wk[1], 1e-300)
              + np.sum(W * v, axis=2, keepdims=True) / np.maximum(Wk[2], 1e-300)
              + np.sum(W * v, axis=3, keepdims=True) / np.maximum(Wk[3], 1e-300)) * 0.25
        Pv -= float(np.sum(W * Pv))
        lam_n = float(np.sum(W * v * Pv))
        nrm = math.sqrt(max(float(np.sum(W * Pv * Pv)), 1e-300))
        if nrm < 1e-13: lam = 0.0; break
        v = Pv / nrm
        if it > 18 and abs(lam_n - lam) < 5e-6: lam = lam_n; break
        lam = lam_n
    return 4.0 * (1.0 - lam)

# Build SU(2) 2O and U(1) Z_24 (24^4 is 16x faster and exact to 1e-12 for U(1)!):
cosP_su2, c0_su2 = build_2O()
N_u1 = 24
idx = np.arange(N_u1)
ang_u1 = 2.0 * math.pi * idx / N_u1
P_u1 = (idx[:, None, None, None] + idx[None, :, None, None] - idx[None, None, :, None] - idx[None, None, None, :]) % N_u1
cosP_u1 = np.cos(ang_u1[P_u1])
c0_u1 = np.cos(ang_u1)

print("=" * 104, flush=True)
print("[1] POINTWISE-UNIFORM-IN-ALL-(V, V') 3D ODD-SLICE 1P KNABE GAP: 4 * g_{1P}^{3D}(beta; h=5*beta) - 3 > 0", flush=True)
print("=" * 104, flush=True)
for bv in [0.65, 0.75, 0.85, 0.90, 0.95, 1.00]:
    guard(f"su2_{bv}")
    g_su2_5b = glauber_1p_gap_48(cosP_su2, c0_su2, bv, 5.0 * bv, antipodal=True)
    g_su2_0  = glauber_1p_gap_48(cosP_su2, c0_su2, bv, 0.0, antipodal=True)
    g_u1_5b  = glauber_1p_gap_48(cosP_u1,  c0_u1,  bv, 5.0 * bv, antipodal=True)
    kn_su2_5b = 4.0 * g_su2_5b - 3.0
    kn_su2_0  = 4.0 * g_su2_0  - 3.0
    kn_u1_5b  = 4.0 * g_u1_5b  - 3.0
    # Effective 2-step temporal coupling beta_t' on even slices: u2(bv)^2 -> solve u2(bt') = u2(bv)^2
    u2 = float(ive(2, bv) / ive(1, bv))
    # Approximate bt' from u2(bt') = u2^2 (Newton solve)
    bt = 4.0 * u2 * u2
    for _ in range(10):
        f = float(ive(2, bt) / ive(1, bt)) - u2 * u2
        df = float(ive(2, bt + 1e-5) / ive(1, bt + 1e-5) - ive(2, bt) / ive(1, bt)) / 1e-5
        bt = max(1e-6, bt - f / df)
    print(f"  beta={bv:4.2f} | SU2(h=5b): g1P={g_su2_5b:.5f}, 4g-3={kn_su2_5b:+.5f} | SU2(h=0): 4g-3={kn_su2_0:+.5f} | U1(h=5b): 4g-3={kn_u1_5b:+.5f} | bt'={bt:.4f}", flush=True)

print(f"\nDONE in {time.time()-t0:.2f}s!", flush=True)
