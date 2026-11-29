"""Search only for positive, native-verified constructions; a failed MILP never proves impossibility. Taking whole shape orbits for found systems is harmless."""
from itertools import permutations
from collections import Counter
from pathlib import Path
from fractions import Fraction
from scipy.optimize import Bounds,LinearConstraint,milp
import json,numpy as np,sys
p=Path(__file__).resolve().parent
def comp(i,k,t=()):
 if i==1:yield t+(k,);return
 for j in range(k+1):yield from comp(i-1,k-j,t+(j,))
C=sorted(c for z in comp(7,5) if (c:=tuple(1-u for u in z)) and ((sum(c[:2])==0 and min(c[:2])>=-1)or(sum(c[:2])==2 and min(c[2:])>=-1)));assert len(C)==156
row=lambda s,c:int(sum(c[i]for i in range(6)if s>>i&1)==1)
ident=tuple(range(7))
def grp(name):
 gens={'sym':[(0,1,3,4,5,6,2),(1,0,2,3,4,5,6),(0,1,3,2,4,5,6)],'cyc':[(0,1,3,4,5,6,2)],'cycswap':[(0,1,3,4,5,6,2),(1,0,2,3,4,5,6)],'refl':[(0,1,2,6,5,4,3)],'one':[]}[name];done={ident};todo=[ident]
 for g in todo:
  for v in gens:
   a=tuple(g[j]for j in v)
   if a not in done:done.add(a);todo.append(a)
 return sorted(done)
def finish(k,groupname,secs,extra=0):
 gg=grp(groupname);G={min(tuple(c[j]for j in g)for g in gg) for c in C};orbs=[sorted({tuple(c[j]for j in g)for g in gg})for c in sorted(G)];V=[s for s in range(64)if s not in(0,3)];D=np.array([[sum(row(s,c)for c in cs) for cs in orbs]for s in V],int);S=np.array([len(cs)for cs in orbs]);m=(29*k+11)//12+extra
 arr=np.unique(D,axis=0);X=np.vstack((S,arr));sol=milp(np.zeros(len(S)),integrality=np.ones(len(S)),bounds=Bounds(0,m//S),constraints=LinearConstraint(X,[m]+[k]*len(arr),[m]+[m]*len(arr)),options={'time_limit':secs,'mip_rel_gap':0})
 if sol.x is None:print(k,m,groupname,len(arr),len(S),'none',sol.status,flush=True);return False
 x=np.rint(sol.x).astype(int);rows=[(list(c),int(t))for t,o in zip(x,orbs)if t for c in o];y=[sum(n*row(s,c)for c,n in rows)for s in range(64)];assert sum(n for c,n in rows)==m and y[0]==y[3]==0 and min(y[s]for s in V)>=k;print(k,m,groupname,'verified',len(rows),Counter(y[s]for s in V),flush=True);(p/f'pair-strict-cover-k{k}-m{m}.json').write_text(json.dumps({'k':k,'m':m,'rows':rows,'hits':y}));return True
if __name__=='__main__':
 jobs=[int(v) for v in sys.argv[1].split(',')];names=sys.argv[2].split(',');secs=float(sys.argv[3]);extra=int(sys.argv[4])if len(sys.argv)>4 else 0
 for k in jobs:
  for name in names:
   if finish(k,name,secs,extra):break
