import io
p="research/fork4/_CONSOLIDATED_VERIFY.py"
t=io.open(p,encoding="ascii",errors="replace").read()
add = '''
# --- 8. L13 (round 33): rho(T)=0 <=> trivial ; sup_{A,B} |<A T B>_c|/(||A||||B||) = rho  (L14)
print("\\n[L13/L14] extremal characterization  sup_{A,B} |<A T B>_c|/(||A||||B||) = rho(T)")
_rng=np.random.default_rng(13); _n=40; _ok=True
for _rho in (0.9,0.5,0.1):
    _ev=np.empty(_n); _ev[0]=1.0; _ev[1]=_rho; _ev[2:]=_rng.uniform(0,_rho*0.999,_n-2)
    _Q,_=np.linalg.qr(_rng.normal(size=(_n,_n))); _T=_Q@np.diag(_ev)@_Q.T; _T=0.5*(_T+_T.T)
    _w,_V=np.linalg.eigh(_T); _o=np.argsort(_w)[::-1]; _w=_w[_o]; _V=_V[:,_o]; _Om=_V[:,0]
    _sup=0.0
    for _ in range(1500):
        _A=_rng.normal(size=(_n,_n)); _A=0.5*(_A+_A.T)
        _B=_rng.normal(size=(_n,_n)); _B=0.5*(_B+_B.T)
        _na=np.linalg.norm(_A,2); _nb=np.linalg.norm(_B,2)
        if _na<1e-12 or _nb<1e-12: continue
        _v=abs(_Om@(_A@_T@_B)@_Om-(_Om@_A@_Om)*(_Om@_B@_Om))/(_na*_nb)
        if _v>_sup: _sup=_v
    _v2=_V[:,1]; _P=np.outer(_Om,_v2)+np.outer(_v2,_Om); _P=_P/np.linalg.norm(_P,2)
    _exact=abs(_Om@(_P@_T@_P)@_Om-(_Om@_P@_Om)**2)
    print("  rho=%-6.2f  random sup=%.6f (<=rho? %s)   optimal=%.6f (==rho? %s)"%(
        _rho,_sup,_sup<=_rho+1e-9,_exact,abs(_exact-_rho)<1e-9))
    _ok = _ok and (_sup<=_rho+1e-9) and (abs(_exact-_rho)<1e-9)
res.append(_ok)
'''
t=t.replace('print("\\n"+"="*70)', add+'\nprint("\\n"+"="*70)')
io.open(p,"w",encoding="ascii").write(t)
print("patched")
