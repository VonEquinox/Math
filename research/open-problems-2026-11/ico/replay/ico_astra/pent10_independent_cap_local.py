from pent10_h7n31_target import *
from pent10_gamma_puncture import stabilizer
from facet_puncture_pent8 import targets5
def prep():
 F=list(targets5());U={frozenset(map(frozenset,t)) for m,t in F};v=set(U);T=[]
 while v:
  t=min(v,key=lambda f:sorted(tuple(sorted(e))for e in f));T.append(t);r={frozenset(frozenset(g[i]if i<30 else 30 for i in s)for s in t)for g in stabilizer};assert r<=v;v-=r
 assert len(T)==4 and sorted(map(len,T))==[31,34,35,36];x=(D/'shape_all.dat').read_text().splitlines();p=O/'pent7cap_4ind.dat'
 with p.open('w')as f:
  print(4,file=f)
  for s in T:print(len(s),*[sum(1<<i for i in v)for v in s],file=f)
  print(len(x),file=f)
  for l in x:t=l.split();print(t[0],*t[7:],file=f)
 print('PASS native cap exact twelve-to-four physical symmetry target reduction, total source count',len(x),flush=True)
if __name__=='__main__':prep()
