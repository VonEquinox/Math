"""Separable 4th-character capacity for the 7D 17-sheet no-cut subproblem; no integer optimizer."""
import sys,itertools,collections,math
from seven_six_nocut_reduction import S,D,R,W
I=range(8);S4=list(itertools.combinations(I,4));A=(3,12,21,12);Dd=(0,6,24,18)
def fst(v):
 d=sum(v)//2;h=[0]
 for c in v[:7]:h+=[x+c for x in h]
 C=[]
 for T in S4:
  u=sum(1<<i for i in T)
  C.append(sum((-1)**((s&u).bit_count())for s,t in enumerate(h)if t==d))
 return C
F={t:set(tuple(sorted(fst(v)))for vv in W[t].values()for v in vv)for t in W}
for no,(u,e) in enumerate(S):
 freq={D[i]:x for i,x in enumerate(u)if x};X=freq.get(A,0)-freq.get(Dd,0);E=sum(e);T=[v for v,c in freq.items()if v not in (A,Dd)for _ in range(c)];co=-6-E;Imin=48-co*-1 # required anomalies for 1 A
 vals=[]
 for w in itertools.product(*(F[t]for t in T)):
  if not w:F0=[0]*70
  else:F0=[sum(v)for v in zip(*w)]
  # Majorization of sums: sum of largest t entries ≤ sum of largest t entries of each.
  # For 17 net free 4 rows if E<42, each placed unit demands ≥(42-E), repeats demand 48; with E>=42 no exclusion here.
  best=0
  for j in range(1,71):
   top=sum(F0[-j:]); # any j chosen supports carrying net A-D >0
   best=max(best,(top+j*(E+6))//48 if (top>=j*(42-E)) else 0)
  vals.append(best)
 print(no+1,'E',E,'A−D',X,'4th freq UB',max(vals),'PASS' if max(vals)>=X else 'EXCLUDED',flush=True)
