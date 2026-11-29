"""Native multiple-pole dictionary for all positive two-row cross-chord comparison ratios. For an anchored triple of physical labels x,y,z normalize the first row to P_x and common column to zero. A second shared column for the pair x,y restricts r_y to finitely many values t; each possible pair-column is beta*P_a-P_x, with exact beta. No numerical/machine precision model."""
from original16_exact_finish import P,E,Q,div,neg,sub,ray,sumq,mul,O,group
from original16_direct_geometry import build
from fractions import Fraction
from math import lcm,gcd
from itertools import permutations
from pathlib import Path
from collections import Counter
import inspect
h=Path(__file__).resolve().parent
def en(x):
 a,b=x;l=lcm(a.denominator,b.denominator);return str(a.numerator*(l//a.denominator))+' '+str(b.numerator*(l//b.denominator))+' '+str(l)
def go():
 s=inspect.getsource(build).split(' assert Counter(map(len,T.values()))')[0]+' return V,T\n';ns={};exec(s,build.__globals__,ns);_,T=ns['build'](h)
 R={};ct=Counter()
 for d0,edges in T.items():
  d=tuple((Q(a),Q(b))for a,b in d0)
  for v in (d,tuple(map(neg,d))):
   L=[]
   for x,y in edges:
    t,err=ray(v,x,y)
    if err:x,y=y,x;t,err=ray(v,x,y)
    assert not err;u=t[3];w=sub(u,v[3]);L.append((x,y,u,w))
   for x,y,u,w in L:
    t=div(w,u);assert (x,y,t)not in R;R[x,y,t]=[(a,b,div(ua,u))for a,b,ua,wb in L];ct[x,y]+=1
 G=group();rem=set(permutations(range(30),3));roots=[]
 while rem:
  x,y,z=min(rem);o={(g[x],g[y],g[z])for g in G};o|={(i,k,j)for i,j,k in o};assert o<=rem;rem-=o;roots.append((x,y,z))
 with (h/'three_source_one_triple.dat').open('w')as f:
  Sl=[[sumq(map(mul,v,p))for p in P]for v in E]
  f.write(' '.join(en(z)for r in Sl for z in r)+'\n'+str(len(R))+'\n')
  for (x,y,t),L in sorted(R.items()):
   f.write(f'{x} {y} {en(t)} {len(L)} '+' '.join(f'{i} {j} {en(b)}'for i,j,b in L)+'\n')
  f.write(str(len(roots))+'\n'+'\n'.join(' '.join(map(str,a))for a in roots)+'\n')
 print('PASS all exact native directed comparison ratios',len(R),'their complete other chord catalogues',sum(map(len,R.values())),'native anchored x,y,z triples after H3 + y/z exchange',len(roots),'finite tree lengths',Counter(ct.values()),flush=True)
if __name__=='__main__':go()
