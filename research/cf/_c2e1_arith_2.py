# C2E1 round 2 arithmetic: L_0(beta) with beta^(K)=0.007, tables, constants
# EST PEAK: < 1 MB (pure scalar arithmetic, no arrays)
import math, time
t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0)); raise SystemExit(3)
print("EST PEAK: 0.0000 GB (scalars only)")
print("DIMCHECK: N/A (pure arithmetic, no lattice operator)")

pi = math.pi
b0 = 11.0/(24.0*pi*pi)
gamma = 3.0*pi*pi/11.0
q = 51.0/121.0
print("gamma_* = %.15f" % gamma)
print("8b0 = %.15f" % (8*b0))
print("1/gamma = %.15f" % (1.0/gamma))
print("q = %.12f" % q)

def a(beta):  # Lambda=1
    return math.exp(-gamma*beta)*beta**q
def L0(beta, bk):
    return math.exp(gamma*(beta-bk))

for bk in [0.007, 0.007029129, 0.01237313, 1.0/36.0]:
    print("betaK=%.9f  beta1=%.12f  L0(1/9)=%.9f  L0(0.5)=%.9f" %
          (bk, bk + math.log(2.0)/gamma, L0(1.0/9.0, bk), L0(0.5, bk)))
    guard()

bk = 0.007
beta1 = bk + math.log(2.0)/gamma
print("--- main table, betaK=0.007 ---")
print("beta1 = %.12f" % beta1)
print("beta(L0=3) = %.12f ; beta(L0=4) = %.12f" %
      (bk + math.log(3.0)/gamma, bk + math.log(4.0)/gamma))
rows = [1.0/9.0, beta1, 0.5, 1.0, 2.0, 2.3, 2.5, 3.0, 10.0]
for beta in rows:
    guard()
    K = (beta - bk)/(8*b0*math.log(2.0))   # b=2
    Ke = (beta - bk)/(8*b0)                # b=e (self-check: K(b=2)=Ke*ln2)
    L = L0(beta, bk)
    print("beta=%.9f  K(b=2)=%.9f  K(b=e)=%.9f  L0=%.9f  ceil=%.0f" %
          (beta, K, Ke, L, math.ceil(L)))

# a_max over beta>0: max of exp(-gamma beta) beta^q at beta=q/gamma
bstar = q/gamma
amax = a(bstar)
print("argmax a: beta=q/gamma=%.12f  a_max=%.12f" % (bstar, amax))
print("a(betaK=0.007)=%.12f ; a(1/9)=%.12f" % (a(0.007), a(1.0/9.0)))
print("ratio a(betaK)/a_max = %.9f" % (a(0.007)/amax))

# CF56 cross-check at beta=2.3
mphys = 1.5
xi = math.exp(gamma*2.3)/mphys
print("xi_lat(2.3)=%.6f  L0(2.3)=%.6f  ratio=%.9f" % (xi, L0(2.3, bk), L0(2.3, bk)/xi))
print("ratio formula = mphys*exp(-gamma*bk) = %.9f" % (mphys*math.exp(-gamma*bk)))

# beta_*(L) = bk + 8b0 ln L
for L in [2, 4, 16, 452]:
    print("beta_*(%d)=%.9f" % (L, bk + 8*b0*math.log(L)))

# L0*a(beta) = exp(-gamma bk) beta^q
for beta in [1.0, 3.0, 10.0]:
    L = L0(beta, bk)
    print("beta=%.3f  L0*a = %.9f   exp(-g*bk)*beta^q = %.9f" %
          (beta, L*a(beta), math.exp(-gamma*bk)*beta**q))

# c1 = c0/(2 a_max) factor
print("1/(2*a_max) = %.9f" % (1.0/(2*amax)))
# (1/9) vs beta1 ratio
print("beta1/(1/9) = %.9f" % (beta1/(1.0/9.0)))
print("ELAPSED %.2fs" % (time.time()-t0))
