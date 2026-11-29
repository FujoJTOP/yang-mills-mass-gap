import numpy as np, io, sys
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_zero_mode_mechanism.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): d_s=2, L=2 -> NL=8 ; plaq=4 ; tp=8")
d_s=2; L=2; ns=L**d_s; NL=d_s*ns
assert NL==8 and comb(2,2)*ns==4
def sid(x,y): return x*L+y
def lid(x,y,a): return a*ns+sid(x%L,y%L)
tp=[]
for x in range(L):
    for y in range(L):
        for d,dd in enumerate(((1,0),(0,1))):
            tp.append((sid(x,y),sid((x+dd[0])%L,(y+dd[1])%L),lid(x,y,d)))
P("")
P("STEP 1: verify lambda_S = 2^N e^{-beta N} sum_{u0} prod_{l notin S} cosh(beta d_l) prod_{l in S} sinh(beta d_l)")
P("        against the direct WHT of F.")
def dvec(u0):
    u0d=[(u0>>s)&1 for s in range(ns)]
    d=np.zeros(NL)
    for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
    return d
def lam_formula(beta,Sset):
    tot=0.0
    for u0 in range(1<<ns):
        d=dvec(u0); pr=1.0
        for l in range(NL):
            pr*= (np.sinh(beta*d[l]) if l in Sset else np.cosh(beta*d[l]))
        tot+=pr
    return (2.0**NL)*np.exp(-beta*NL)*tot
def Fvec(beta):
    out=np.zeros(1<<NL)
    for u0 in range(1<<ns):
        d=dvec(u0); arr=np.ones(1)
        for ll in range(NL):
            a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
            n=arr.size; new=np.empty(2*n); new[:n]=arr*a; new[n:]=arr*b; arr=new
        out+=arr
    return out*np.exp(-beta*NL)
def wht(a):
    a=a.copy(); n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
beta=1.0
F=Fvec(beta); Lw=wht(F); l0=Lw[0]
P("  %-12s %-20s %-20s"%("S","WHT lam_S","formula"))
for s in (0,1,2,3):
    Lwv=lam_formula(beta,{s}); 
    idx=1<<s
    P("  {%d}%-9s %-20.10e %-20.10e"%(s,"",Lw[idx],Lwv))
P("")
P("STEP 2: per-u0 contributions for |S|=1 (S={0}), beta=1.0")
P("  %-6s %-30s %-20s"%("u0","d vector","prod_{l in S} sinh * prod_{l notin S} cosh"))
tot=0.0
for u0 in range(1<<ns):
    d=dvec(u0); pr=1.0
    for l in range(NL):
        pr*= (np.sinh(beta*d[l]) if l==0 else np.cosh(beta*d[l]))
    tot+=pr
    P("  %-6d %-30s %-20.10e"%(u0,str(d.astype(int)),pr))
P("  sum = %.10e  (should be 0)"%tot)
P("")
P("STEP 3: is there a partner u0' with d -> -d on link 0 only ?")
for u0 in range(1<<ns):
    d0=dvec(u0)
    for u1 in range(1<<ns):
        d1=dvec(u1)
        if abs(d1[0]+d0[0])<1e-12 and np.allclose(d1[1:],d0[1:]) and abs(d0[0])>0.5:
            P("  u0=%d d0[0]=%+d  <->  u1=%d d1[0]=%+d  (rest equal? %s)"%(u0,int(d0[0]),u1,int(d1[0]),np.allclose(d1[1:],d0[1:])))
            break
    else: continue
    break
P("")
P("STEP 4: the actual partner structure: for each u0, which u1 gives the SAME (d_1..d_7) with d_0 negated?")
cnt=0
for u0 in range(1<<ns):
    d0=dvec(u0)
    part=[u1 for u1 in range(1<<ns) if abs(dvec(u1)[0]+d0[0])<1e-12 and np.allclose(dvec(u1)[1:],d0[1:])]
    if part: cnt+=1
P("  number of u0 having such a partner = %d / %d"%(cnt,1<<ns))
P("  (if 0, the cancellation is NOT a simple pairwise d_0 -> -d_0 symmetry)")
OUT.close()
