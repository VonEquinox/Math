'''Independent census from exact nullspaces of four concrete projective directions; compares against full general degenerate planar-type enumeration, logged search outcomes, and the three genuinely four-line positive controls.'''
from verify_low6_types import wg,circuits
from gale_degen_reduce import key
from pathlib import Path
from itertools import combinations,permutations,product
from math import prod
from collections import Counter
import sys
H=Path(__file__).parent
def go(n,partial=False):
 D=[(1,0,0),(1,1,0),(1,2,0),(0,1,0)];B=[v for w in D for v in(w,tuple(-a for a in w))];K=circuits(B);SK=set(K)
 autos=[]
 for a in permutations(range(4)):
  for f in product(range(2),repeat=4):
   p=tuple(2*a[i//2]+((i%2)^f[i//2])for i in range(8))
   if all(tuple(sorted(p[i]for i in c))in SK for c in K):autos.append(p)
 assert len(autos)==16
 def norm(m):return min(tuple(m[i]for i in p)for p in autos)
 raw={};seen=set()
 for z in (0,1):
  for m0 in wg(11-z,8):
   m=tuple(m0)
   if any(m[i]+m[i+1]==0 for i in range(0,8,2))or(z,m)in seen:continue
   orb={(z,tuple(m[i]for i in p))for p in autos};seen.update(orb);m=min(orb)[1]
   sets=[c for c in K if all(m[i]for i in c)];cover=set().union(*map(set,sets))if sets else set()
   if any(m[i]and i not in cover for i in range(8)):continue
   N=z+sum(prod(m[i]for i in c)for c in sets)
   if N<n:continue
   C=[1<<i for i in range(z)];ix=z;a=[]
   for v in m:a.append(list(range(ix,ix+v)));ix+=v
   for c in sets:C.extend(sum(1<<i for i in q)for q in product(*(a[i]for i in c)))
   if any(sum(bool(c&(1<<i|1<<j))for c in C)<4 for i,j in combinations(range(11),2)):continue
   raw[z,m]=N
 actual={};tags={};word={}
 for l in Path(f'/tmp/ico_degen{n}.list').read_text().splitlines():
  z,s,N,*C=l.split();z=int(z);N=int(N);w=tuple(tuple(map(int,t.split(',')))for t in s.rstrip(';').split(';'))
  if len(w)!=4:continue
  m=sum(w,());kk=(z,norm(m));assert kk not in actual;actual[kk]=N;tag='fourl'+str(z)+'_'+''.join(str(p)+chr(97+h)for p,h in w);tags[kk]=tag;word[kk]=f'{z}_'+''.join(str(p)+chr(97+h)for p,h in key(s))+'_'
 assert actual==raw
 attr={}
 for p in [H/f'gale_fourl{n}.log',H/f'gale_fourltail{n}.log',*H.glob(f'gale_fourldeep{n}*.log')]:
  if p.exists():
   for l in p.read_text().splitlines():
    a=l.split()
    if len(a)>4 and a[1]=='n,circuits':
     assert a[-1]in ('NONE','OPEN','FOUND')and a[-1]!='FOUND'
     attr.setdefault(a[0],set()).add(a[-1])
 old={}
 for p in [H/f'gale_degen{n}run.log',H/f'gale_retry{n}d2.log',H/f'gale_cyclic{n}d3.log',H/f'gale_quota{n}d3.log',H/f'gale_tail{n}d3.log',*H.glob('ico_last35_*.log'),H/f'gale_all{n+4}_{n}.log',H/f'gale_all{n+5}_{n}.log']:
  if p.exists():
   for l in p.read_text().splitlines():
    a=l.split()
    if len(a)>4 and a[1]=='n,circuits'and a[2]==str(n)and a[-1]=='NONE':old[a[0].rsplit('_',1)[0]+'_']=1
 missing=[];c=Counter()
 for kk,N in raw.items():
  good=(word[kk]in old or 'NONE'in attr.get(tags[kk],()))
  c[N,good]+=1
  if not good:missing.append(tags[kk])
 print(n,'orientational-nullspace vs raw-order census matches every one of',len(raw),'physical four-line types; excluded',len(raw)-len(missing),'unknown',missing,flush=True)
 if not partial:assert not missing
 for name in ('gale_four_control.log','gale_holoray5_control.log'):
  ll=(H/name).read_text().splitlines();assert sum(l.endswith(' FOUND')for l in ll)==3
if __name__=='__main__':
 for n in(30,32):go(n,len(sys.argv)>1)
