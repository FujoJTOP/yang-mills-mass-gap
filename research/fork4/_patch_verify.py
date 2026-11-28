import re, io
p="research/fork4/_VERIFY_R55_R80.py"
t=io.open(p,encoding="utf-8").read()
old='chk("m_free*L -> 2pi", abs(40*2*np.sin(np.pi/40)-2*np.pi)<1e-3, "%.6f vs %.6f"%(40*2*np.sin(np.pi/40),2*np.pi))'
new=('m40=40*2*np.sin(np.pi/40); pred=2*np.pi*(1-np.pi**2/(6*40**2))\n'
     'chk("m_free*L -> 2pi  (with O(1/L^2) correction)", abs(m40-pred)<1e-6,\n'
     '    "%.6f vs 2pi=%.6f ; 2pi(1-pi^2/(6L^2))=%.6f"%(m40,2*np.pi,pred))')
t=t.replace(old,new)
io.open(p,"w",encoding="utf-8").write(t)
print("patched:", new in io.open(p,encoding="utf-8").read())
