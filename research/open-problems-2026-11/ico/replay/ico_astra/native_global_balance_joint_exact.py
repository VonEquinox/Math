"""After forced-path capacity, iteratively subtract every determined positive
rational-quadratic term. A zero remainder makes an optional right entry truly
zero (all selected row entries in its exact type are strictly positive).
When the remainder of a cell has one possible label its product is fixed.
Free gauges are never assigned to prove impossibility. H3 relabelling below
is confirmed on EVERY one of the 360 original coefficient entries."""
from native_graph_disconnected_k2_types import *
from fractions import Fraction as F
from functools import lru_cache,reduce
from collections import defaultdict
from itertools import combinations
p=h;t=T;line=[list(map(int,l.split()))for l in(t/'globalBalancedExponent.dat').open()];S=[l[0]for l in line];H=[sum(1<<j for j,s in enumerate(S)if s>>i&1)for i in range(12)];X=[l[1:]for l in line];orig=[list(map(int,l.split()))for l in(h/'eleven_native/H3target.dat').open()];Gp=[];U=(F(1),F(0));O=(F(0),F(0));PH=(F(0),F(1))
def perm(m,g):return sum(1<<g[i]for i in range(len(g))if m>>i&1)
for cp in orig:
 rp=[H.index(perm(b,cp))for b in H];assert all(X[j][i]==X[cp[j]][rp[i]]for j in range(30)for i in range(12));Gp.append((cp,rp))
def mult(a,b):x,y=a;z,t=b;return x*z+y*t,x*t+y*z+y*t
def ratio(a,b):
 z,t=b;n=z*z+z*t-t*t;return mult(a,((z+t)/n,-t/n))
def solve(n,m,us):
 js=[j for j in range(30)if m>>j&1];parent=[list(range(42))for k in us];wt=[[U]*42 for k in us];zs=set();cn={(i,j):[(k,i,j)for k,a in enumerate(us)if a>>i&1 and a&S[j]==a]for j in js for i in range(12)if X[j][i]>=0}
 def find(k,i):
  if parent[k][i]!=i:
   a=parent[k][i];r=find(k,a);wt[k][i]=mult(wt[k][i],wt[k][a]);parent[k][i]=r
  return parent[k][i]
 def fixed(k,i,j):
  if(k,j)in zs:return O
  if find(k,i)==find(k,12+j):return ratio(wt[k][i],wt[k][12+j])
  return None
 for it in range(60):
  changed=False
  for (i,j),slot in cn.items():
   val=(U,PH)[X[j][i]];aa=[]
   for k,a,b in slot:
    q=fixed(k,a,b)
    if q is None:aa.append(k)
    else:val=sub(val,q)
   sg=sign(val)
   if sg<0 or not aa and val!=O:return ('contradiction',it)
   if not aa:continue
   if sg==0:
    for k in aa:
     if any(find(k,b)==find(k,12+j)for b in range(12)if us[k]>>b&1):return ('zero',it)
     zs.add((k,j));changed=True
   elif len(aa)==1:
    k=aa[0];x=find(k,i);y=find(k,12+j);assert x!=y;z=mult(val,ratio(wt[k][12+j],wt[k][i]));parent[k][x]=y;wt[k][x]=z;changed=True
  if not changed:break
 # Can TRUE unrestricted gauges all =1 solve? Optional factor column w/o any
 # fixed products can be set zero; a positive found assignment proves lower.
 vv=[]
 for k,a in enumerate(us):
  uu={i:wt[k][i] for i in range(12)if a>>i&1 and find(k,i)>=0};fb=[]
  for j in js:
   if (k,j)in zs or a&S[j]!=a:fb.append(O);continue
   b=find(k,12+j);fb.append(ratio(U,wt[k][12+j])if any(find(k,i)==b for i in uu)else O)
  vv.append((uu,fb))
 for l,j in enumerate(js):
  for i in range(12):
   y=sum2([mult(u.get(i,O),v[l])for u,v in vv]);x=O if X[j][i]<0 else(U,PH)[X[j][i]]
   if x!=y:return('open',it)
 return ('feasible',vv)
def sum2(s):return sum(q[0]for q in s),sum(q[1]for q in s)
if __name__=='__main__':
 FILE='/tmp/ico9sixpure/globalBalJointSurvive.dat';data={}
 for l in open(FILE):
  n,m,*us=map(int,l.split());data.setdefault((n,m.bit_count()),set()).add((m,tuple(sorted(us))))
 for k in [(6,7),(5,5),(4,4),(6,6)]:
  Q=data.get(k,set());full=len(Q);ct=Counter();reprs=[];found=False;print('rank-cap actual',k,'raw',len(Q),flush=True)
  while Q:
   m,us=next(iter(Q));orb={(perm(m,c),tuple(sorted(perm(a,r)for a in us)))for c,r in Gp};assert orb<=Q;Q-=orb;s,out=solve(k[0],m,us);ct[s]+=len(orb);reprs.append((m,us,s,len(orb)))
   if s=='feasible'and not found:
    found=True;cert=dict(n=k[0],j=[j for j in range(30)if m>>j&1],u=[{i:[str(a),str(b)]for i,(a,b)in v[0].items()}for v in out],v=[[[str(a),str(b)]for a,b in v[1]]for v in out]);(t/f'globalBalancedSharp{k[0]}_{k[1]}.json').write_text(json.dumps(cert,separators=(',',':')))
  print('real cell result',k,'checked',full,'orbits',len(reprs),'status',dict(ct),flush=True);(t/f'globalBalancedPaths_{k[0]}_{k[1]}.json').write_text(json.dumps(reprs,separators=(',',':')))
