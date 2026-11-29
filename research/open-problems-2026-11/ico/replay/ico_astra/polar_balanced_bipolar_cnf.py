"""Balanced width <=b and ordinary rank <=5. Each actual non-direct multi-target height normalizes to one of TWO signs of the common projected line. Distinct heights of the same sign cannot be zero-compatible at any shared target; opposite signs may be simultaneously compatible at at most ONE target. Every target must be direct or have both signs. Pure SAT necessities, no need to assume geometry-positive optional amplitudes."""
from pathlib import Path
import json,sys
from itertools import combinations
from collections import Counter
h=Path(__file__).resolve().parent
def gen(out,b=13,first=None,allowed=None):
 X=json.loads((h/'polar_value_table_full.json').read_text());C=sorted(c for r,c,v in X['rectangles']if c.bit_count()>=2 and(allowed is None or c in allowed));n=len(C);L=[];vs={}
 def v(*a):
  if a not in vs:vs[a]=len(vs)+1
  return vs[a]
 def add(*a):L.append(a)
 def bound(xx,k,tag):
  n=len(xx)
  if k>=n:return
  if k==0:
   for a in xx:add(-a)
   return
  for i,a in enumerate(xx):
   for d in range(1,min(k,i+1)+1):
    y=v('aux',tag,i,d)
    if d==1:add(-a,y)
    else:add(-a,-v('aux',tag,i-1,d-1),y)
    if i>=d:add(-v('aux',tag,i-1,d),y)
   if i>=k:add(-a,-v('aux',tag,i-1,k))
 T=[[v('s',s,c)for c in C]for s in range(2)];direct=[v('dir',j)for j in range(32)]
 for j in range(32):
  for s in range(2):
   a=[x for c,x in zip(C,T[s])if c>>j&1];add(direct[j],*a);bound(a,1,('disjoint',j,s))
 for i,c in enumerate(C):
  add(-T[0][i],-T[1][i])
  for k,h0 in enumerate(C[:i]):
   if(c&h0).bit_count()>1:add(-T[0][i],-T[1][k]);add(-T[1][i],-T[0][k])
 bound(T[0]+T[1]+direct,b,'total');bound(T[0],b//2,'smaller-sign');maxd=max([j for j in range(b+1)if 32-j<=((b-j)//2)*((b-j)-(b-j)//2)]+[-1]);assert maxd>=0;bound(direct,maxd,'direct')
 if first is not None:
  # This is valid only in an explicitly partitioned family of positive representatives (optional exploration).
  add(T[0][C.index(first)])
 out=Path(out);out.write_text('p cnf %d %d\n'%(len(vs),len(L))+''.join(' '.join(map(str,a))+' 0\n'for a in L));print('balanced bipolar CNF b',b,'multi face masks',n,'variables',len(vs),'clauses',len(L),'maxdirect',maxd,'anchored',first,flush=True)
 return C,T,direct
if __name__=='__main__':gen(sys.argv[1],int(sys.argv[2])if len(sys.argv)>2 else 13)
