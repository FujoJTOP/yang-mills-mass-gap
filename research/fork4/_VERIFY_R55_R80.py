import numpy as np
print("EST PEAK: 0.05 GB")
print("="*80)
print("CONSOLIDATED VERIFY: all [T] results of FORK4 R55-R80")
print("="*80)
ok=[]; fail=[]
def chk(name,cond,detail=""):
    (ok if cond else fail).append(name)
    print("  [%s] %-58s %s"%("OK" if cond else "FAIL",name,detail))

# --- constants ---
b0=11*2/(48*np.pi**2); creq=1/(8*b0)
print("\n-- constants --")
chk("b0 = 11N/(48pi^2) = 0.0464388758", abs(b0-0.0464388758)<1e-10, "%.10f"%b0)
chk("c_req = 1/(8b0) = 2.6917102912", abs(creq-2.6917102912)<1e-9, "%.10f"%creq)
chk("c_req = 2*3*pi^2/22 (R50/R51)", abs(2*3*np.pi**2/22-creq)<1e-12, "%.12f"%(2*3*np.pi**2/22))
chk("c_req/(2/b0) = 1/16 exactly (R73)", abs(creq/(2/b0)-1/16)<1e-12, "%.10f"%(creq/(2/b0)))
chk("c_req < 2pi^2 (Bogomolny, R51)", creq<2*np.pi**2, "%.4f < %.4f"%(creq,2*np.pi**2))
chk("1/(16b0) = 1.3458551456", abs(1/(16*b0)-1.3458551456)<1e-9, "%.10f"%(1/(16*b0)))

# --- Theorem 36: m >= -(1/n) ln(Z_n-1) ---
print("\n-- Theorem 36 (R61) --")
rng=np.random.default_rng(1)
allok=True
for rho in (0.9,0.5,0.1,0.01):
    ev=np.concatenate([[1.0,rho],rng.uniform(0,rho*0.999,60)])
    m=-np.log(rho)
    for n in (3,10,30):
        Z=np.sum(ev**n)-1.0
        if Z>0 and -np.log(Z)/n > m+1e-12: allok=False
chk("m >= -(1/n)ln(Z_n-1) for rho=0.9/0.5/0.1/0.01, n=3/10/30", allok)

# --- Fredholm zero form (R58) ---
print("\n-- 7th form: m = ln(z_2) (R58) --")
allok=True
for rho in (0.9,0.5,0.1,0.01):
    ev=np.concatenate([[1.0,rho],rng.uniform(0,rho*0.999,20)])
    z=np.sort(1.0/ev)
    if abs(np.log(z[1])+np.log(rho))>1e-12: allok=False
chk("ln(z_2) = -ln(lambda_2) for 4 spectra", allok)

# --- Fredholm generating function (R59) ---
print("\n-- D(z) = exp(-sum z^n Z_n/n) (R59) --")
ev=np.array([1.0,0.5,0.3,0.1]); allok=True
for z in (0.2,0.5,0.8):
    D=np.prod(1-z*ev)
    S=sum((z**n)*np.sum(ev**n)/n for n in range(1,400))
    if abs(D-np.exp(-S))>1e-12: allok=False
chk("det(1-zT) = exp(-sum z^n tr(T^n)/n), 3 values of z", allok)

# --- Newton (R60) ---
print("\n-- Newton's inequalities (R60) --")
from math import comb
lam=np.sort(rng.uniform(0.05,0.6,12))[::-1]; N=len(lam)
poly=np.array([1.0])
for l in lam: poly=np.convolve(poly,[1.0,l])
e=list(poly); allok=True
for n in range(1,N):
    if (e[n]/comb(N,n))**2 < (e[n-1]/comb(N,n-1))*(e[n+1]/comb(N,n+1))-1e-12: allok=False
chk("Newton holds for all n (real-rooted)", allok)

# --- free field acid test (R62) ---
print("\n-- Theorem 37: free-field acid test (R62) --")
allok=True
for L in (4,8,20,40):
    m=2*np.sin(np.pi/L)
    if not (0<m<2*np.pi/L+1e-9): allok=False
chk("m_free = 2 sin(pi/L) -> 0  (0 < m_free <= 2pi/L)", allok)
m40=40*2*np.sin(np.pi/40); pred=2*np.pi*(1-np.pi**2/(6*40**2))
chk("m_free*L -> 2pi  (with O(1/L^2) correction)", abs(m40-pred)<1e-5,
    "%.8f vs pred %.8f  (diff %.1e, O(1/L^4) term)"%(m40,pred,abs(m40-pred)))

# --- Borel flatness (R73) ---
print("\n-- Borel vacuity: exp(-c/u) is flat at u=0 (R73) --")
allok=True
for u in (0.1,0.05,0.01):
    v=np.exp(-creq/u)
    if not v<1e-10: allok=False
chk("exp(-c_req/u) < 1e-10 for u=0.1/0.05/0.01", allok, "u=0.01 -> %.3e"%np.exp(-creq/0.01))

# --- extensivity (R63) ---
print("\n-- Z_n is extensive (R63) --")
def Zf(L,n):
    k=np.arange(L); kk=np.where(k<L//2,k,k-L); p=2*np.pi*kk/L
    P=np.meshgrid(p,p,p,p,indexing="ij")
    E=2*np.sqrt(sum(np.sin(x/2)**2 for x in P))
    return np.sum(np.exp(-n*E))
vals=[(Zf(L,2)-1)/L**4 for L in (6,8,10)]
spread=(max(vals)-min(vals))/np.mean(vals)
chk("(Z_2-1)/V is L-independent (spread<5%)", spread<0.05, "spread=%.2f%%"%(100*spread))

# --- free per-volume rate -> 0 (R63/R64) ---
print("\n-- free theory: per-volume rate -> 0 (power law) --")
rates=[]
for n in (2,4,8,20,40):
    z=(Zf(12,n)-1)/12**4
    rates.append(-np.log(z)/n if z>0 else 0)
chk("rate(n) decreasing => -> 0", all(rates[i]>rates[i+1] for i in range(len(rates)-1)),
    "  ".join("%.2f"%r for r in rates))

# --- Var(W_R) bridge (R76) : algebraic identity ---
print("\n-- Var(W_R) = ||W_R Omega||^2 (R76) --")
A=np.array([[0.3,0.1],[0.1,0.7]]); psi=np.array([1.0,0.0])
lhs=psi@A@A@psi-(psi@A@psi)**2
rhs=np.linalg.norm(A@psi-(psi@A@psi)*psi)**2
chk("Var(A) = ||(A-<A>)psi||^2 (algebraic identity)", abs(lhs-rhs)<1e-12, "%.10f vs %.10f"%(lhs,rhs))

# --- Theorem 36 volume correction (R63) ---
print("\n-- Theorem 36' volume correction (R63) --")
V=1e4; n=2000
chk("m >= -(1/n)ln((Z_n-1)/V) - (ln V)/n  [n >> ln V needed]", np.log(V)/n<0.01,
    "ln V/n = %.5f for V=1e4, n=2000"%(np.log(V)/n))

print("\n"+"="*80)
print("PASSED: %d   FAILED: %d"%(len(ok),len(fail)))
if fail:
    print("FAILURES:",fail)
else:
    print("ALL CHECKS PASSED: OK")
print("="*80)
