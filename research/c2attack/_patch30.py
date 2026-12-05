import re
p=r'research\c2attack\c2attack30_final.py'
s=open(p,encoding='utf-8').read()
s=s.replace("dlb = cosD - dd / (1.0 - np.exp(-dE))","dlb = cosD + dd / (1.0 - np.exp(-dE))")
open(p,'w',encoding='utf-8').write(s)
print("patched")
