import numpy as np, io, sys, time
t0=time.time(); sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 1.2 GB")
def build(L):
    Lx,Ly,Lz=L; n2=Lx*Ly*Lz
    def sid(x,y,z): return (x*Ly+y)*Lz+z
    def lid(x,y,z,d): return d*n2+sid(x%Lx,y%Ly,z%Lz)
    NL=3*n2; plaq=[]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for (a,b) in ((0,1),(0,2),(1,2)):
                    e1=[0,0,0]; e2=[0,0,0]; e1[a]=1; e2[b]=1
                    plaq.append([lid(x,y,z,a),lid(x+e1[0],y+e1[1],z+e1[2],b),
                                 lid(x,y,z,b),lid(x+e2[0],y+e2[1],z+e2[2],a)])
    tp=[]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for d,dd in enumerate(((1,0,0),(0,1,0),(0,0,1))):
                    tp.append((sid(x,y,z),sid((x+dd[0])%Lx,(y+dd[1])%Ly,(z+dd[2])%Lz),lid(x,y,z,d)))
    return NL,plaq,tp,n2
L=(2,2,2); beta=0.5
NL,plaq,tp,n2=build(L); N=2**NL
print("L=%s NL=%d N=%d u0=%d beta=%.2f"%(str(L),NL,N,2**n2,beta))
F=np.zeros(N)
expcache={}
for u0 in range(2**n2):
    u0d=[(u0//(2**s))%2 for s in range(n2)]
    d=np.zeros(NL)
    for (s1,s2,ll) in tp:
        d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
    arr=np.ones(1)
    for ll in range(NL):
        n=arr.size
        a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
        new=np.empty(2*n)
        new[:n]=arr*a; new[n:]=arr*b
        arr=new
    F+=arr
    if time.time()-t0>200:
        print("  TIME GUARD at u0=%d/%d (%.0fs)"%(u0,2**n2,time.time()-t0)); raise SystemExit(3)
print("  F built in %.0fs: range [%.6e, %.6e]"%(time.time()-t0,F.min(),F.max()))
np.save("research/cf/F_222_b0.5.npy",F)
print("  saved research/cf/F_222_b0.5.npy")
