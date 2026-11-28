import numpy as np
print("EST PEAK: 0.03 GB")
print("="*78)
print("RG STEP: Hessian bound under blocking WITH a Savvidy-like negative mode")
print("  exact identity:  G''(x) = E[d2F|x] - Var(d_x F|x)   [stein-rg ENTRY eq.(1)]")
print("  F(x,y) = -k/2 x^2 + g/4 x^4 + c/2 y^2 + gamma x y + delta/4 y^4")
print("="*78)
def lse(a):
    m=a.max(); return m+np.log(np.exp(a-m).sum())
def make(k,g,c,gam,delta):
    return (lambda x,y: -0.5*k*x*x+0.25*g*x**4+0.5*c*y*y+gam*x*y+0.25*delta*y**4,
            lambda x,y: -k+3*g*x*x,
            lambda x,y: -k*x+g*x**3+gam*y)
def marginal(k,g,c,gam,delta,nx=2001,xmax=4.0,ny=4001,ymax=8.0):
    F,dxx,dxf=make(k,g,c,gam,delta)
    xs=np.linspace(-xmax,xmax,nx); ys=np.linspace(-ymax,ymax,ny); dy=ys[1]-ys[0]; h=xs[1]-xs[0]
    G=np.empty(nx); Ed2=np.empty(nx); Vd=np.empty(nx)
    for i,x in enumerate(xs):
        f=F(x,ys); L=lse(-f)
        G[i]=-(L+np.log(dy))
        w=np.exp(-f-L)
        m1=np.sum(w*dxf(x,ys)); m2=np.sum(w*dxf(x,ys)**2)
        Ed2[i]=np.sum(w*dxx(x,ys)); Vd[i]=m2-m1*m1
    G=G-G.min()
    px=np.exp(-G); Z=np.sum(px)*h; px=px/Z          # density, int px dx = 1
    return xs,px,G,Ed2,Vd,h
def report(tag,k,g,c,gam,delta):
    xs,px,G,Ed2,Vd,h=marginal(k,g,c,gam,delta)
    Gpp=np.gradient(np.gradient(G,h),h)
    sup=np.abs(xs)<=2.0
    ident=np.max(np.abs((Gpp-(Ed2-Vd))[sup]))
    P = lambda mask: np.sum(px[mask])*h
    m=px>px.max()*1e-10
    EEd2=np.sum(px[m]*Ed2[m])*h; VVd=np.sum(px[m]*Vd[m])*h
    ratio=VVd/EEd2 if abs(EEd2)>1e-300 else np.nan
    micro=-k+3*g*xs**2
    print("  %-18s microH<0 %5.1f%% | Var/E[d2]=%.4f | <G''>=%7.4f | P(G''>=0)=%.3f | P(G''>=.98)=%.3f | id.err=%.1e"%(
        tag,100*P(m&(micro<0)),ratio,np.sum(px[m]*Gpp[m])*h,P(Gpp>=0),P(Gpp>=-1e-9),ident))
    return ratio,ident
print("\n--- identity check (should be << 1) ---")
report("convex",-1.0,1.0,2.0,0.2,0.0)
print("\n--- globally convex control (gd>0, no negative mode) ---")
for gam in (0.2,1.0,2.0):
    report("convex gam=%.1f"%gam,-1.0,1.0,2.0,gam,0.0)
print("\n--- Savvidy-like negative mode (k>0) ---")
for gam in (0.3,0.8,1.5,2.5):
    report("neg gam=%.1f"%gam,1.0,1.0,2.0,gam,0.0)
print("\n--- stronger non-Gaussianity in y ---")
for dl in (0.5,2.0,5.0):
    report("delta=%.1f"%dl,1.0,1.0,2.0,0.8,dl)
