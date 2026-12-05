# C2ATTACK-46 step 4: numeric confirmation of the counterexample family.
# h(1)=h(2)=1, h(j)=q^j (j>=3), 0<q<1  =>  h non-increasing  =>  criterion C_k holds for ALL k.
# a_k = H_k/k!,  H_k = prod_{j<=k} h(j).   f_q(z) = sum a_k z^k -> e_2(z)=1+z+z^2/2 as q->0,
# whose zeros are -1 +- i.  Hurwitz: zeros of f_q converge to -1 +- i, hence are NON-REAL.
import time
t0 = time.time()
def guard(lim=200):
    if time.time() - t0 > lim:
        print("TIME GUARD: abort"); raise SystemExit(3)

print("EST PEAK: 0.01 GB")
import mpmath as mp
mp.mp.dps = 40

def make_f(q, J=2, K=400):
    H = mp.mpf(1); a = [mp.mpf(1)]; h = []
    for j in range(1, K + 1):
        hj = mp.mpf(1) if j <= J else q ** j
        h.append(hj); H *= hj; a.append(H / mp.factorial(j))
    def f(z):
        s = mp.mpf(0); zp = mp.mpf(1)
        for ak in a:
            s += ak * zp; zp *= z
            if abs(ak * zp) < mp.mpf(10) ** (-45) and abs(zp) < 1:
                pass
        return s
    return f, h

print("=" * 78)
print("criterion margin  min_k (h(k)/h(k+1) - 1)   (>=0  <=>  all C_k hold)")
print("zero of f_q nearest -1+i     (e_2 zero: -1 + 1.0j)")
print("=" * 78)
for qv in ("0.5", "0.1", "0.01", "1e-3", "1e-6"):
    guard()
    q = mp.mpf(qv)
    f, h = make_f(q)
    marg = min(h[k] / h[k + 1] - 1 for k in range(len(h) - 1))
    z0 = mp.findroot(f, mp.mpc(-1, 1), tol=mp.mpf("1e-30"), maxsteps=200)
    print("q=%-7s  min margin=%-12s  zero = %s   |Im|= %s" %
          (qv, mp.nstr(marg, 8), mp.nstr(z0, 15), mp.nstr(abs(mp.im(z0)), 10)))

print()
print("e_2 zeros:", mp.nstr(1 + 1j, 8), mp.nstr(-1 + 1j, 8), mp.nstr(-1 - 1j, 8))
print("elapsed %.1fs" % (time.time() - t0))
