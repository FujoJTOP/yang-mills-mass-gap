import numpy as np, io, sys
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_K_spectrum_true.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): d_s=2, L=2 -> NL=d_s*L^d_s=8 ; plaq=C(2,2)*L^2=4 ; tp=8")
d_s=2; L=2; ns=L**d_s; NL=d_s*ns
assert NL==8 and comb(2,2)*ns==4
def sid(x,y): return x*L+y
def lid(x,y,a): return a*ns+sid(x%L,y%L)
tp=[]
for x in range(L):
    for y in range(L):
        for d,dd in enumerate(((1,0),(0,1))):
            tp.append((sid(x,y),sid((x+dd[0])%L,(y+dd[1])%L),lid(x,y,d)))
def Fvec(beta):
    out=np.zeros(1<<NL)
    for u0 in range(1<<ns):
        u0d=[(u0>>s)&1 for s in range(ns)]
        d=np.zeros(NL)
        for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
        arr=np.ones(1)
        for ll in range(NL):
            a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
            nn=arr.size; new=np.empty(2*nn); new[:nn]=arr*a; new[nn:]=arr*b; arr=new
        out+=arr
    return out*np.exp(-beta*NL)
def wht(a):
    a=a.copy(); n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
def popc(x): return bin(x).count("1")
P("")
P("%-6s %-18s %-18s %-14s %-14s %-14s"%("beta","lam_empty","lam_(|S|=1) mean","ratio","tanh(beta)","spread(|S|=1)"))
for beta in (0.1,0.5,1.0,2.0,3.0):
    F=Fvec(beta)
    Lw=wht(F)
    l0=Lw[0]
    r1=[Lw[i]/l0 for i in range(1<<NL) if popc(i)==1]
    P("%-6.2f %-18.8e %-18.8e %-14.8f %-14.8f %-14.3e"%(
        beta,l0,np.mean(r1),np.mean(r1),np.tanh(beta),max(r1)-min(r1)))
P("")
P("=== also: all |S|=k levels ===")
for beta in (1.0,2.0):
    F=Fvec(beta); Lw=wht(F); l0=Lw[0]
    P("beta=%.1f : lam_S/lam_empty by |S|:"%beta)
    for k in range(0,NL+1):
        v=[Lw[i]/l0 for i in range(1<<NL) if popc(i)==k]
        if not v: continue
        P("   |S|=%-2d  n=%-4d  mean=%-14.6e  min=%-14.6e  max=%-14.6e  tanh^k=%-14.6e"%(
            k,len(v),np.mean(v),min(v),max(v),np.tanh(beta)**k))
    P("")
P("=== reading ===")
P("  lam_S/lam_empty is the TRUE spectrum of K. if it equals tanh(beta)^{|S|} then CF135 holds.")
P("  a large spread at fixed |S| means the character basis is NOT the eigenbasis of K.")
OUT.close()
