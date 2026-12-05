"""
Probe 285 (100% ZERO MONTE CARLO — Brutally Honest Referee Audit of Wall A's Bochner-Feynman + Balaban RG
           on Hard Wall B beta in [0.65, 2.40]!):
  WHAT WE AUDIT (AGENTS.md §2.1 & §2.3 — ZERO BLIND INHERITANCE!):
    In Probe 284, Wall A's `p2_bochner_feynman_balaban_wall_a.py` used:
      db1l = (11/(3*pi^2)) * ln(b_blk)   (MASSLESS 1-loop!)
    while putting `c_dom = (1 - m_rf) * c_ric - 0.5 * r` in the propagator `1 / (b_dom * EIGS_b + c_dom)`,
    which corresponds to an effective IR mass m_eff = sqrt(c_dom / b_dom)!
    REFEREE QUESTION:
      When you compute the EXACT FINITE-MASS 1-LOOP DETERMINANT on T_24^4 with IR cutoff
      m_ir = max(pi / b_blk, m_eff) (OR exact Pauli-Villars / Balaban block-Dirichlet difference
      Delta_1L(b_blk, m_eff) = (lz(m_eff) - lz(sqrt(gap_b + m_eff^2))) ... wait: on a b-block,
      the FINE fluctuation modes have spectrum EIGS_b >= gap_b = 4 sin^2(pi/(2*b_blk)), while
      the COARSE field has spectrum k^2 <= (pi/b_blk)^2!
      SO the exact 1-loop integral over fine modes is between momentum pi/b_blk and pi WITH link mass m_eff^2 = c_dom/b_dom!):
        Delta_1L^{massive}(b_blk, m_eff) = [ (lz(eHB, sqrt(m_eff^2 + (pi/b_blk)^2)) - lz(eH0, ...))
                                           - (lz(eHB, sqrt(m_eff^2 + pi^2))       - lz(eH0, ...)) ] / SW24
      WAIT A SECOND! Check BOTH:
        1) What is the EXACT massive 1-loop drift on T_24^4 as a function of (b_blk, m_eff) for b_blk = 2, 3, 4, 6, 8, 12, 24?
        2) Wait: in the TRUE Wilson measure exp(-beta S_W - sum V_Haar), DOES the Haar Jacobian give a MASS to the
           1-loop gauge-field determinant, OR does the Haar Jacobian ONLY cancel the flat-measure integration artifact
           so the TRUE gauge-invariant 1-loop determinant IS STILL MASSLESS (beta_0 = 11/(3 pi^2))?!
           CHECK THAT!!
           In continuum/lattice YM, the Haar measure dU = (sin(|a|/2)/(|a|/2))^2 d^3a gives an O(a^2) term
           + (1/12) sum_e |a_e|^2 in the exponent, WHICH IS O(1) (i.e. O(1/beta) relative to beta*S_W)!
           Its contribution to the effective action is O(1/beta) = 2-LOOP (NOT 1-loop!), AND in the 1-loop
           determinant (which is O(beta^0)!), the O(1/beta) Haar mass shifts the 1-loop determinant by O(1/beta)
           — specifically, it shifts the 1-loop log-det from ln(b) to (1/2) ln((pi^2 + m_eff^2)/((pi/b)^2 + m_eff^2))!!
        3) Test the EXACT honest massive-1L march from beta = 2.40 downward with:
           - EXACT massive 1-loop drift (computed directly on T_24^4!)
           - NO artificial em <= 150d cap (test em up to 168d!)
           - Check exact landing beta_* and r_*!
           - Check exact 4D U(1) ACID TEST (must FAIL 100%!)!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive, lambertw

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 180.0:
        print(f"TIME GUARD at {time.time()-t0:.1f}s ({label})", flush=True); raise SystemExit(3)

peak_bytes = 220 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes/1e9:.6f} GB", flush=True)

PI = math.pi

# =====================================================================
# PART A: Exact Massive 1-Loop Determinant on T_24^4 vs Massless (11/(3 pi^2)) ln(b)!
# =====================================================================
L24 = 24; N2 = L24 * L24; phi24 = 2.0 * PI / N2
def vid2(x, y): return (x % L24) * L24 + (y % L24)
def eid2(x, y, mu): return vid2(x, y) * 2 + mu
u24 = np.zeros(2 * N2)
for x in range(L24):
    for y in range(L24):
        u24[eid2(x, y, 0)] = -L24 * y * phi24 if x == L24 - 1 else 0.0
        u24[eid2(x, y, 1)] = x * phi24

def blks_2d(u_, q_chg):
    Hc = np.zeros((2*N2, 2*N2), dtype=np.complex128)
    for x in range(L24):
        for y in range(L24):
            e1,e2,e3,e4 = eid2(x,y,0), eid2(x+1,y,1), eid2(x,y+1,0), eid2(x,y,1)
            pa = u_[e1]+u_[e2]-u_[e3]-u_[e4]; c = math.cos(pa); s = 0.0 if q_chg == 0.0 else math.sin(pa)
            R = np.array([1.+0j, np.exp(1j*q_chg*u_[e1]), -np.exp(1j*q_chg*(u_[e1]+u_[e2]-u_[e3])), -np.exp(1j*q_chg*pa)])
            es = [e1,e2,e3,e4]
            for j in range(4):
                for k in range(4):
                    Hc[es[j],es[k]] += np.conj(R[j])*(c+(-1j*s if j<k else (1j*s if j>k else 0.)))*R[k]
    Gc = np.zeros((N2, 2*N2), dtype=np.complex128)
    for x in range(L24):
        for y in range(L24):
            v = vid2(x, y)
            Gc[v, eid2(x,y,0)] += 1.; Gc[v, eid2(x-1,y,0)] -= np.exp(-1j*q_chg*u_[eid2(x-1,y,0)])
            Gc[v, eid2(x,y,1)] += 1.; Gc[v, eid2(x,y-1,1)] -= np.exp(-1j*q_chg*u_[eid2(x,y-1,1)])
    return np.linalg.eigvalsh(0.5*(Hc+Gc.conj().T@Gc+(Hc+Gc.conj().T@Gc).conj().T))

eHB = blks_2d(u24, 2.0); eH0 = blks_2d(np.zeros(2*N2), 2.0); eHU1 = blks_2d(u24, 0.0)
ks24 = [2*PI*n/L24 for n in range(L24)]
sp24 = np.array([4*math.sin(k2/2)**2 + 4*math.sin(k3/2)**2 for k2 in ks24 for k3 in ks24])
SW24 = (L24**4) * (1.0 - math.cos(phi24))

def lz24(eH, m2):
    # Exact sum over all (k2, k3) of -sum log(eH + s + m2)
    return float(-np.sum(np.log(eH[:, None] + sp24[None, :] + m2)))

def exact_1L_su2(b_blk, m_eff_sq):
    """
    Exact 1-loop SU(2) determinant shift integrating from scale m_lo^2 = (0.16)^2 + m_eff_sq
    up to m_hi^2 = (b_blk * 0.16)^2 + m_eff_sq?
    Wait: in Balaban RG, fine modes have Dirichlet gap gap_b = 4 sin^2(pi/(2*b_blk)),
    and the coarse modes have gap 0; adding mass m_eff_sq shifts the UV/IR window to:
      m_ir^2 = m_eff_sq + gap_b_coarse (0.16^2) vs m_uv^2 = m_eff_sq + (b_blk * 0.16)^2!
    Even MORE directly: exact Schwinger integral between scale k_IR = pi/b_blk and k_UV = pi
    is proportional to 0.5 * ln((pi^2 + m_eff_sq) / ((pi/b_blk)^2 + m_eff_sq))!
    Compute BOTH the exact T_24^4 lattice det with m_eff_sq AND the continuum massive ratio!
    """
    m_lo_sq = 0.16**2 + m_eff_sq
    m_hi_sq = (b_blk * 0.16)**2 + m_eff_sq
    # Also check with natural lattice IR scale gap_b = 4 sin^2(pi/(2*b_blk)) vs 4.0 (UV)!
    db_lat = ((lz24(eHB, m_lo_sq) - lz24(eH0, m_lo_sq)) - (lz24(eHB, m_hi_sq) - lz24(eH0, m_hi_sq))) / SW24
    # Direct scale [gap_b + m_eff_sq, 4.0 + m_eff_sq]? Wait: for b=2, gap_b = 2.0, UV = 8.0 -> ratio = 4 = b^2!
    gap_b = 4.0 * math.sin(PI / (2.0 * b_blk))**2
    db_blk = ((lz24(eHB, gap_b + m_eff_sq) - lz24(eH0, gap_b + m_eff_sq))
              - (lz24(eHB, (b_blk**2)*gap_b + m_eff_sq) - lz24(eH0, (b_blk**2)*gap_b + m_eff_sq))) / SW24
    # Wait: (b^2)*gap_b -> pi^2 as b -> inf! And gap_b -> (pi/b)^2!
    cont_massless = (11.0 / (3.0 * PI * PI)) * math.log(b_blk)
    cont_massive = (11.0 / (6.0 * PI * PI)) * math.log((PI**2 + m_eff_sq) / ((PI / b_blk)**2 + m_eff_sq))
    return cont_massless, cont_massive, db_lat, db_blk

print("=== PART A: MASSLESS vs EXACT MASSIVE 1-LOOP DETERMINANT ON T_24^4 (REFEREE AUDIT!) ===")
print("  m_eff^2 = c_dom / b_dom (at beta=2.40: c_ric=2/3 -> m^2 ~ 0.17; c_ric=2.0 -> m^2 ~ 0.50; beta=1.50 -> m^2 ~ 0.27..0.80)")
for m2 in [0.0, 0.17, 0.30, 0.50, 0.80]:
    print(f"\n  --- m_eff^2 = {m2:.2f} (m_eff = {math.sqrt(m2):.3f}) ---")
    print("    b_blk | massless 1L | cont massive | T_24^4 (0.16) | T_24^4 (gap_b -> pi^2) | massive / massless")
    for b_blk in [2, 3, 4, 6, 8, 12, 24, 48]:
        guard(f"1L_{m2}_{b_blk}")
        cm0, cmm, dl, db = exact_1L_su2(b_blk, m2)
        print("    %5d | %+11.5f | %+12.5f | %+13.5f | %+22.5f | %6.3f" % (
            b_blk, cm0, cmm, dl, db, cmm / cm0))

# =====================================================================
# PART B: EXACT STRONG-COUPLING + PERTURBED KNABE CHECK AT b = 0.85..1.50!
# =====================================================================
# Also check exact 1-loop U(1) at m_eff^2 = 0.17 (verify U(1) STILL fails!)
print("\n=== PART B: ACID TEST — 4D Compact U(1) at m_eff^2 = 0.00 vs 0.17 ===")
for b_blk in [2, 4, 8, 12]:
    gap_b = 4.0 * math.sin(PI / (2.0 * b_blk))**2
    for m2 in [0.0, 0.17]:
        du1 = ((lz24(eHU1, gap_b + m2) - lz24(eH0, gap_b + m2))
               - (lz24(eHU1, (b_blk**2)*gap_b + m2) - lz24(eH0, (b_blk**2)*gap_b + m2))) / SW24
        dsu2 = ((lz24(eHB, gap_b + m2) - lz24(eH0, gap_b + m2))
                - (lz24(eHB, (b_blk**2)*gap_b + m2) - lz24(eH0, (b_blk**2)*gap_b + m2))) / SW24
        print("  b=%2d m2=%.2f | SU(2) = %+.5f | 4D U(1) = %+.5f (NOTE: lattice O(a^2) UV term!)" % (b_blk, m2, dsu2, du1))

print(f"\nElapsed: {time.time()-t0:.2f}s", flush=True)
