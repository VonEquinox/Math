"""Optional stronger replay of the six terminal certificates as actual
support bounds. Keep EACH of the nine fixed shapes separate, so overlap
between fixed shapes is counted with multiplicity (never as a union)."""
from t10_44_joint_orbits import *
@lru_cache(None)
def pin():
 phase={(ig,b,a,d,j):(F0,F1,Z)for ig,b,a,d,j,F0,F1,Z in json.loads((P/'t10_44_physical_residual_cases.json').read_text())}
 out={}
 for key,(a0,b0,Z) in phase.items():
  ig,b,a,d,j=key
  E0=tuple(map(tuple,g[ig][0]));V=D[E0,tuple(Z)]
  (f,x,s),=a0;(c,y,u),=b0
  s=tuple(map(tuple,s));u=tuple(map(tuple,u))
  R0=shp(E0,V,b,tuple(f),a^x,s)+shp(E0,V,b,tuple(c),d^y,u)+(V[b],)
  assert len(R0)==9
  R=[frame(v)for v in R0]
  out[key]=tuple(sum(a!=O for a in col)for col in zip(*R))
 return out
aux=pin()
ms={}
for t,k in markdata():ms[t]=aux[k[:5]]
assert len(ms)==600
good=Counter()
for t,o,n in blocks:
 q=stamp(t);w=old[q] # generated and exact-checked bounded weights
 lo,_,L=exact_charge(t,w)
 known=sum(x*a for x,a in zip(w,ms[t]))
 cost=known+sum(max(sum(ww for ww,a in zip(w,p)if a!=O)for p in Y)for Y in L)
 assert cost<lo,(q,n,lo,cost)
 # Transport each known shape's aggregate multiplicity, independently
 # checking the exact data in all member templates.
 def moved(w,ip):
  a=[0]*120
  for j,v in enumerate(w):a[ip[j]]=v
  return tuple(a)
 for g0 in G:
  assert ms[move(t,g0)]==moved(ms[t],g0[-1])
 K={x for x in w if x};assert len(K)==1
 c,=K
 assert lo%c==cost%c==0
 print('PURE BOOLEAN mark demand and aggregate labelled maximum',lo//c,cost//c,'including all nine separately',n,flush=True)
 good[lo//c,cost//c]+=n
assert sum(good.values())==600
print('PASS pure labelled support certificate',dict(good),flush=True)
