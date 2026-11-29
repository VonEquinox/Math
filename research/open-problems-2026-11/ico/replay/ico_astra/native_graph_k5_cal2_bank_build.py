"""Export independently checkable fixed integer load tests on all true direction types. The cell orbit maps act only on the target. A source need not share any symmetry. Bank input covers all real true parameter values; an absent strict cut is explicitly open."""
from native_graph_k5_cal2_support_atlas import *
from native_graph_k5_cal2_generalweights import getgroups
from math import gcd
from functools import reduce
from collections import Counter
z=t/'cal2';bdir=z/'weightsBank';bdir.mkdir(exist_ok=True);seed=int(sys.argv[1])if len(sys.argv)>1 else 0
families=list((t/'cal1').glob('*.weighted.json'))+list((t/'cal1').glob('*.bins.json'))+[z/'full10LastQuota.json']+list(z.glob('p[2-9]_*.json'));families=sorted(families,key=lambda f:f.name);HIT=lambda e,r:r[0]>>e[0]&r[1]>>e[1]&1;raw=[];seen=set();trans=[]
for ff in families:
 u=json.load(ff.open());s=[]
 for w,need,e in u['w']:
  if len(e)==2:
   if e[0]<0:assert e[1]in fixed;d=2;assert not any(r[0]>>(e[1])&1 for r in hinge)
   else:i,j=e;assert S[i][j]!=O;d=1-sum(HIT(e,r)for r in hinge)
  else:
   i,j,k,l=e;assert sign(sub(mul(S[i][j],S[k][l]),mul(S[i][l],S[k][j])))>0;d=2-sum(HIT((i,j),r)or HIT((k,l),r)for r in hinge)
  assert need==d>0 and int(w)==w and w>0;s.append((int(w),int(d),tuple(e)))
 div0=reduce(gcd,(q[0]for q in s));s=sorted((w//div0,d,e)for w,d,e in s)
 if tuple(s)in seen:continue
 seen.add(tuple(s));raw.append((ff.name,s))
for h in range(20):
 a,b,g=gperm[h]
 for n,S0 in raw:
  s=[]
  for w,d,e in S0:
   if len(e)==2:
    if e[0]<0:x=(-1,a[e[1]])
    else:x=(a[e[0]],b[e[1]])
   else:
    i,j,k,l=e;u,v=sorted(((a[i],b[j]),(a[k],b[l])));x=(*u,*v)
   s.append((w,d,x))
  s.sort();trans.append((n,h,s))
js=bdir/f'weights{seed}.json';js.write_text(json.dumps(trans,separators=(',',':')));fp=(bdir/f'weights{seed}.dat').open('w');print(len(trans),file=fp)
for n,h,s in trans:
 print(len(s),sum(w*d for w,d,e in s),file=fp)
 for w,d,e in s:
  if e[0]==-1:q=[e[1],-1,-1,-1]
  elif len(e)==2:q=[*e,-1,-1]
  else:q=e
  print(w,*q,file=fp)
fp.close();Q=[]
for L in range(2,10):
 M=json.load((z/f'parts{L}.json').open())
 for i,(E,R,B)in enumerate(M):
  stack=getgroups(E,R,B);Q.append((L,i,stack))
with(bdir/f'models{seed}.dat').open('w')as f:
 print(len(Q),file=f)
 for L,i,st in Q:print(L,i,len(st),*(v for tr in st for v in tr),file=f)
print('EXPORTED',len(raw),'distinct initial exact weights, native rotations',len(trans),'states',len(Q),flush=True)
