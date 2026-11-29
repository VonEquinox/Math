"""Standalone standards-only replay, raw (n+1)-label normal orbits, exact supporting lines plus an all-real Hadamard certificate. Compile without -DNDEBUG."""
from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as F
from itertools import permutations
from math import lcm
from collections import Counter
import json,subprocess,sys
p=Path(__file__).resolve().parent;dims=list(map(int,sys.argv[1:]))or list(range(3,8))
with TemporaryDirectory()as tmp:
 t=Path(tmp);exe=t/'real';subprocess.run(['g++','-O3','-std=c++17',p/'all_real.cpp','-o',exe],check=True)
 for n in dims:
  N=n+1;b=n-1;d=json.loads((p/f'n{n}.json').read_text());K=[tuple(v)for v in d['classes']]
  def ky(a,v):return min(((a,v),(2-a,b-v)),key=lambda z:(sum(z),*z))
  def native(m):return ky((m&3).bit_count(),(m&~3).bit_count())
  ids=[-1]+[K.index(native(m))for m in range(1,1<<n)];sz=[ids.count(i)for i in range(len(K))];assert d['sizes']==sz and K[-1]==native(3)and sz[-1]==1
  dl=[];ls=[];prior=-1;breaks=[]
  for l,r,cf,beta,y in d['lines']:
   l,r,cf,beta=map(F,(l,r,cf,beta));y=list(map(F,y));assert min(y)>=0 and y[-1]==beta and sum(s*u for s,u in zip(sz[:-1],y[:-1]))==cf
   de=lcm(*(v.denominator for v in y));dl.append([de]+[int(u*de)for u in y]);ls.append((cf,beta));breaks.append(l);assert len(dl)==1 and l==0 or l==prior;prior=r
  assert ls[-1]==(0,1);g=[a+bv for a in permutations(range(2))for bv in permutations(range(2,N))];linesz=len(g)
  # Assign by raw affine coordinates and count identical marked orbits at end. Averages are exact fractions.
  normcache={}
  def raw(d,c):
   k=d,tuple(c)
   if k not in normcache:
    hit=[0]*(1<<n)
    for a in g:
     coeff=[c[x]for x in a];sums=[0]*(1<<n)
     for s in range(1,1<<n):
      u=s&-s;sums[s]=sums[s-u]+coeff[u.bit_length()-1];hit[s]+=sums[s]==d
    normcache[k]=hit
   return normcache[k]
  for j,x in enumerate(breaks):
   h=[F(0)]*(1<<n);mass=F(0)
   for dd,c,w in d['primal'][str(x)]:
    u=F(w);assert dd>0 and len(c)==N and sum(c)==2*dd and u>0;mass+=u;r=raw(dd,c)
    for s in range(1,1<<n):h[s]+=u*r[s]/linesz
   assert h[0]==0 and h[3]==x and min(h[s]for s in range(1,1<<n)if s!=3)>=1
   assert mass==max(a+bb*x for a,bb in ls)==ls[j][0]+ls[j][1]*x and (j==0 or mass==ls[j-1][0]+ls[j-1][1]*x)
  lut=[K.index(ky(a,j-a))if 0<=j-a<=b and a<=2 and (a,j-a) not in ((0,0),(2,b))else -1 for j in range(n+1)for a in range(3)]
  def payload(q):return str(len(K))+' '+str(len(q))+'\n'+' '.join(map(str,lut))+'\n'+''.join(' '.join(map(str,v))+'\n'for v in q)
  tab=t/'integerprices';tab.write_text(payload(dl));res=subprocess.run([exe,str(n),tab],capture_output=True,check=True,text=True);assert not res.stdout;print(res.stderr.strip(),flush=True)
  # Deliberate forbidden normal price: through marked q sell q at 2>1, should be rejected.
  bad=[[1]+[0]*(len(K)-1)+[2]];tab.write_text(payload(bad));res=subprocess.run([exe,str(n),tab,'1'],capture_output=True,text=True,check=True);assert len(res.stdout.strip().split())==N+1 and 'genuine' in res.stderr
  print(n,'native endpoint mixture and all supporting lines PASS; marked-q bad price rejected;',len(ls),'linear regimes:',[(str(a),str(q))for a,q in ls],flush=True)
