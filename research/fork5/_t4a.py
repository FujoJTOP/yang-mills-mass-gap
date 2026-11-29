import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.1 GB")
# (1,1) spatial : 1 site, 2 links.  Z2 exact transfer matrix.
n2=1; NL=2; N=1<<NL
idx=np.arange(N)
def c(a,b): return 1.0 if a==b else -1.0
print("="*78)
print("FORK5-T4a: Z2 (1,1) exact transfer matrix (sanity check of the general formula)")
print("="*78)
print()
print("  NL=%d links, %d states, n2=%d site, u0 has %d values"%(NL,N,n2,1<<n2))
print()
def gap(beta):
    # spatial plaquette: U1 U2 U1^-1 U2^-1 for Z2 = 1 always  => S_sp = 0
    # so M_f = 1
    # temporal plaquettes: i=1 uses link 0, i=2 uses link 1 ; U0 on the single site
    # P_i = U0 * a_i(t+1) * U0 * a_i(t) = a_i(t+1)*a_i(t)   (U0^2=1)
    # => K independent of U0 !!
    K=np.zeros((N,N))
    for a in range(N):
        for b in range(N):
            s=0.0
            for u0 in range(1<<n2):
                e=0.0
                for i in range(2):
                    ai=1.0 if ((a>>i)&1)==0 else -1.0
                    bi=1.0 if ((b>>i)&1)==0 else -1.0
                    P=ai*bi
                    e+= 1-P
                s+=np.exp(-beta*e)
            K[a,b]=s
    K=0.5*(K+K.T)
    ev=np.linalg.eigvalsh(K)
    return ev[-1],ev[-2],-np.log(ev[-2]/ev[-1])
print("  NOTE: for (1,1) the spatial plaquette is trivial (U1U2U1^-1U2^-1 = 1) => M_f = 1")
print("        and U0^2 = 1 => P_i = a_i b_i is independent of U0 => K = 2*exp(...)")
print()
print("  %-8s %-18s %-18s %-16s"%("beta","lam1","lam2","m"))
for beta in (0.5,1.0,2.0,4.0):
    l1,l2,m=gap(beta)
    print("  %-8.2f %-18.8e %-18.8e %-16.8e"%(beta,l1,l2,m))
print()
print("  interpretation: the 4 states split into 'a=b' (weight 2) and others")
print("  => the model has a trivial gap structure, NOT a mass gap.")
