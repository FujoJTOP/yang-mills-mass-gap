# C2ATTACK-46 step 3: decisive test of the Newton coefficient criterion.
#   criterion  C_k : a_k^2 >= a_{k-1} a_{k+1} (1 + 1/k)     (all k>=1)
#   [T] equivalence (proved in the doc):  C_k for all k  <=>  h(k):=k*a_k/a_{k-1} is non-increasing.
# Counterexample family:  h = (1,1,q^3,q^4,q^5,...)  ->  a_k = H_k/k!,  H_k = prod_{j<=k} h(j).
# As q -> 0 the function tends to e_2(z) = 1+z+z^2/2, whose zeros are z = -1 +- i  (NOT real).
import time
t0 = time.time()
def guard(lim=200):
    if time.time() - t0 > lim:
        print("TIME GUARD: abort"); raise SystemExit(3)

print("EST PEAK: 0.01 GB")
import mpmath as mp
mp.mp.dps = 40

def build(q, J=2, K=60):
    h = []
    for j in range(1, K + 1):
        if j <= J:
            h.append(mp.mpf(1))
        else:
            h.append(q ** j)
    H = mp.mpf(1); a = [mp.mpf(1)]
    for j in range(1, K + 1):
        H *= h[j - 1]
        a.append(H / mp.factorial(j))
    return a, h

print("=" * 78)
print("criterion C_k  (Nu_k := r_k/(r_{k+1}(1+1/k))-1 >= 0)   and  max |Im zero|")
print("=" * 78)
for q in (mp.mpf(1), mp.mpf("0.5"), mp.mpf("0.1"), mp.mpf("0.01"),
          mp.mpf("1e-3"), mp.mpf("1e-6")):
    guard()
    a, h = build(q)
    # criterion
    worst = mp.mpf(1e9); kworst = None
    for k in range(1, 40):
        if a[k + 1] == 0:
            continue
        nu = (a[k] / a[k - 1]) / ((a[k + 1] / a[k]) * (1 + mp.mpf(1) / k)) - 1
        if nu < worst:
            worst, kworst = nu, k
    # zeros of the truncation
    coeffs = [a[k] for k in range(41)][::-1]
    try:
        rts = mp.polyroots(coeffs, maxsteps=400, extraprec=400)
    except Exception as e:
        rts = []
    maxim = mp.mpf(0); zbig = None
    for r in rts:
        if abs(mp.im(r)) > maxim:
            maxim, zbig = abs(mp.im(r)), r
    print("q=%-8s  min_k Nu_k = %-13s (k=%s)   max|Im zero| = %-12s  argmax: %s" %
          (mp.nstr(q, 4), mp.nstr(worst, 6), kworst,
           mp.nstr(maxim, 6), mp.nstr(zbig, 6) if zbig is not None else "-"))

print()
print("reference: zeros of e_2(z)=1+z+z^2/2  ->  z = -1 +- i")
print("elapsed %.1fs" % (time.time() - t0))
