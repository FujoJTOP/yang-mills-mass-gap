import numpy as np
mine_buggy = np.array([3.0,3.3333333333,4.0,4.4278775383,4.795870,5.018744,5.202585,5.337224,5.453943])
mine_eigsh = np.array([3.0,3.3333333333,4.0,4.4278775383,4.8000000000,5.0311184047,5.2246672414,5.3538803172,5.4735220370])
for nm,v in (("ROUND341(buggy)",mine_buggy),("ROUND343(eigsh, authoritative)",mine_eigsh)):
    g=6.0-v
    r=g[1:]/g[:-1]
    print("%-32s  6-Wmax = %s"%(nm, np.round(g,6)))
    print("%-32s  ratios = %s  mean=%.4f"%("", np.round(r,4), r.mean()))
print()
print("=== fit 6-Wmax ~ C * L^jm  (linear fit on log) ===")
for nm,v in (("ROUND341(buggy)",mine_buggy),("ROUND343(eigsh)",mine_eigsh)):
    g=6.0-v; jm=np.arange(1,10)
    p=np.polyfit(jm, np.log(g), 1)
    print("  %-24s  L = %.6f   C = %.6f   (ROUND361 said 0.82)"%(nm, np.exp(p[0]), np.exp(p[1])))
