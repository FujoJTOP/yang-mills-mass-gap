import numpy as np, time
t0=time.time()
print("EST PEAK: 0.6 GB")
print("="*78)
print("R217: the CORRECT 3D Z2 transfer matrix -- is the gap FINITE (unlike 2D) ?")
print("="*78)
print()
print("  [T] 3D: spatial slice = Lx x Ly.  states = 2 Lx Ly spatial links.")
print("      T = T_V^{1/2} T_H T_V^{1/2}:")
print("        T_V(U) = exp(beta * sum_{xy plaquettes})          (spatial plaquettes)")
print("        T_H(U,U') = sum_V exp(beta * sum_{xt,yt plaquettes})")
print("      (xt): chi = Ux(x,y) V(x+1,y) U'x(x,y) V(x,y)")
print("      (yt): chi = Uy(x,y) V(x,y+1) U'y(x,y) V(x,y)")
print()

def build(Lx,Ly,beta):
    S=2*Lx*Ly
    ns=1<<S
    def bits(m):
        return ((m>>np.arange(S))&1).astype(np.int8)*2-1
    U=np.array([bits(m) for m in range(ns)])
    fx=lambda x,y: (x*Ly+y)          # Ux index
    fy=lambda x,y: (Lx*Ly + x*Ly+y)  # Uy index
    # spatial plaquettes (only U)
    P=np.zeros(ns)
    for x in range(Lx):
        for y in range(Ly):
            P += U[:,fx(x,y)]*U[:,fy((x+1)%Lx,y)]*U[:,fx(x,(y+1)%Ly)]*U[:,fy(x,y)]
    TV=np.exp(beta*P/2.0)
    # (xt) and (yt) prefactors: depend on U and U'
    # chi_xt = Ux(x,y) * U'x(x,y) * V(x+1,y) * V(x,y)
    Axt=np.zeros((ns,Lx*Ly),dtype=np.int64)   # for each U: Ux(x,y)*Ux(x,y) -> 1 always for same U
    # we compute per U: the vector of Ux(x,y) values (since chi uses Ux * U'x)
    return U,fx,fy,TV,ns,S

def transfer(Lx,Ly,beta):
    U,fx,fy,TV,ns,S=build(Lx,Ly,beta)
    nt=Lx*Ly
    Vb=((np.arange(1<<nt)[:,None]>>np.arange(nt)[None,:])&1).astype(np.int8)*2-1
    # (xt) plaquette sign for given U,U',V : Ux(x,y)*U'x(x,y)*V(x+1,y)*V(x,y)
    ux=np.zeros((ns,nt)); uy=np.zeros((ns,nt))
    for x in range(Lx):
        for y in range(Ly):
            ux[:,x*Ly+y]=U[:,fx(x,y)]
            uy[:,x*Ly+y]=U[:,fy(x,y)]
    # V shifted
    Vx=np.zeros((1<<nt,nt)); Vy=np.zeros((1<<nt,nt))
    for x in range(Lx):
        for y in range(Ly):
            Vx[:,x*Ly+y]=Vb[:,((x+1)%Lx)*Ly+y]
            Vy[:,x*Ly+y]=Vb[:,x*Ly+((y+1)%Ly)]
    # exponent for each (U,U',V): sum over sites of ux*ux'*Vx*V + uy*uy'*Vy*V
    T=np.zeros((ns,ns))
    for a in range(ns):
        cxt=(ux[a][None,:]*Vx)   # (nv, nt)
        cyt=(uy[a][None,:]*Vy)
        # for each b: sum_x (cxt * ux[b]) + sum (cyt*uy[b])
        sxc=cxt@ux[a]  # placeholder
        for b in range(ns):
            e=np.sum(cxt*ux[b],axis=1)+np.sum(cyt*uy[b],axis=1)
            T[a,b]=np.sum(np.exp(beta*e))
    T=TV[:,None]*T*TV[None,:]
    return (T+T.T)/2

print("  %-12s %-8s %-18s %-16s"%("slice","states","gap m","m * (perimeter?)"))
for (Lx,Ly) in [(2,1),(1,2),(2,2)]:
    if time.time()-t0>190:
        print("  TIME GUARD"); break
    T=transfer(Lx,Ly,1.0)
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    m=-np.log(w[1]/w[0])
    print("  %-12s %-8d %-18.8e %-16s"%("%dx%d"%(Lx,Ly),2*Lx*Ly,m,""))
print()
print("  [T] in 2D the analogous object gave m = Lx * sigma (extensive, -> inf).")
print("  [T] here: if m stays O(1) as the slice grows, 3D Z2 HAS a genuine mass gap.")
print("  elapsed %.1fs"%(time.time()-t0))
