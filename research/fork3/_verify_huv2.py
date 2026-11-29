import math
print("EST PEAK: 0.01 GB")
a_list=[0.5,0.1,0.01]
print("  %-8s %-12s %-14s %-14s"%("a","p_min","phat2(p_min)","G=1/phat2"))
for a in a_list:
    L=1.0/a; pmin=2*math.pi/L
    e=(4.0/(a*a))*math.sin(a*pmin/2)**2
    print("  %-8.3f %-12.6f %-14.6e %-14.6f"%(a,pmin,e,1.0/e))
print()
print("  fork2 reported: a=0.5 -> 0.125 ; 0.1 -> 2.53 ; 0.01 -> 253.3")
print()
print("  === and c_art for the free field at a=0.1 ===")
a=0.1
p=[1.0,0,0,0]  # arbitrary fixed physical p
p2=sum(x*x for x in p); sp4=sum(x**4 for x in p)
phat2=sum(4*math.sin(a*x/2)**2/a**2 for x in p)
A=phat2-p2
c=A/(-(a*a/12)*sp4)
print("  c_art(free, a=0.1) = %.10f"%c)
print("  fork2 reported 0.9999009416 ; my earlier _check_free_vs_model.py also gave 0.9999009416")
