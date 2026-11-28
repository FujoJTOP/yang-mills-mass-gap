import numpy as np, scipy.sparse as sp, time, os, sys
from scipy.sparse.linalg import eigsh
d=os.environ.get("DDIR","research/unconditional/w7/_data_jm7")
def rd_i32(p):
    b=open(p,'rb').read(); return np.frombuffer(b,dtype=np.int32)
def rd_f64(p):
    b=open(p,'rb').read(); return np.frombuffer(b,dtype=np.float64)
t0=time.time()
ind=rd_i32(d+"/M_indptr.i32"); idx=rd_i32(d+"/M_indices.i32"); dat=rd_f64(d+"/M_data.f64")
nO=len(ind)-1
M=sp.csr_matrix((dat,idx,ind),shape=(nO,nO))
print("[loaded nO=%d nnz=%d %.1fs]"%(nO,M.nnz,time.time()-t0),flush=True)
ev=eigsh(M,k=24,which="LA",return_eigenvectors=False,ncv=90,tol=1e-11)
ev=np.sort(ev)[::-1]
print("=== %s : TOP V_G eigenvalues in S4-trivial rep (eigsh) ==="%d)
for i in range(min(12,len(ev))):
    print("  lam[%2d]=%.10f  gap=%.8f"%(i,ev[i],ev[0]-ev[i]))
dg=1
while dg<len(ev) and (ev[0]-ev[dg])<1e-7: dg+=1
print(">>> d=%d  lam1=%.10f lam2=%.10f lam3=%.10f"%(dg,ev[0],ev[1],ev[2]))
print("[DONE %.0fs]"%(time.time()-t0))

