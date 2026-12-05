import mpmath as mp
mp.mp.dps=40
PI=mp.pi
def get_ih(beta):
    NM=int(1.5*float(beta))+80
    e=mp.e**(-mp.mpf(beta))
    return NM,[mp.besseli(n,mp.mpf(beta))*e for n in range(NM+2)]
for beta in (20,40):
  for m in (2,4):
    for t in (mp.mpf("0.4"),mp.mpf("1.7")):
      NM,ih=get_ih(beta); i1=ih[1]
      r=[mp.mpf(0)]+[ih[n]/i1 for n in range(1,NM+1)]
      S=mp.mpf(0)
      for n in range(1,NM+1):
        S+=mp.mpf(n)*r[n]**m*mp.sin(n*t)
      L=mp.log(2)+m*beta+m*mp.log(i1)+mp.log(S)
      c=mp.cos(t/m)
      main=beta*m*c+mp.log(beta)-mp.mpf(m-1)/2*mp.log(beta*c)+mp.log(mp.sin(t/m))
      print("beta=%s m=%d t=%s  logS=%s L=%s main=%s resid=%s"%(beta,m,mp.nstr(t,3),mp.nstr(mp.log(S),8),mp.nstr(L,10),mp.nstr(main,10),mp.nstr(beta*(L-main),8)))
