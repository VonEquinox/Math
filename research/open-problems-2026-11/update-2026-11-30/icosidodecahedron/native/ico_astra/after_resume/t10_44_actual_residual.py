"""Each of the four actual balanced grid rays is compelled, including the
one-use corner. Eliminate original uncalibrated slots at all rows where
some corner is zero. Even the relaxed affine height split must have the
correct nonzero failure support, not just an arbitrary shared endpoint."""
import json
from itertools import combinations
from functools import lru_cache
from collections import Counter
from real_rays import *
from original_eleven_cone_game import A
from polar_threelevel_pencils import add
from gale_full_vertex_space import U
g=json.loads((P/'rank5_all_real_graphs.json').read_text())
D={(E,Z):V for _,_,V,E,Z in models((22,))}
assert len(D)==6
def sc(m):return tuple(x for x in range(30)if m>>x&1)
def negv(v):return tuple(neg(x)for x in v)
def scaled(v,q):return tuple(mul(x,q)for x in v)
def cur(v):
 a=next(x for x in v if x!=O);return tuple(div(x,a)for x in v)
@lru_cache(None)
def gr(E,V,b,fs,for1,packed):
 X=[V[k]for k in fs if k!=b]
 assert len(X)==3
 j,=sc(for1)
 for k,mask in packed:
  assert mask in [15,23]
  W=[*X,V[E[j][int(mask==23)]]]
  K=ker(list(zip(*(negv(v)if i==3 or i==k else v for i,v in enumerate(W)))))
  assert len(K)==1
  q=K[0]
  if sign(q[0])<0:q=negv(q)
  assert all(sign(v)>0 for v in q)
  L=[scaled(A,b)for A,b in zip(W,q)]
  off=[i for i in range(3)if i!=k]
  hs=tuple([L[3],L[off[0]],L[off[1]],L[k]])
  w0=[];free=[];caps=[]
  for h,hh,x,y in zip(*hs):
   a=sub(h,x);lo=a if sign(a)>0 else O
   hi=h if sign(sub(h,hh))<0 else hh
   if sign(sub(hi,lo))<0:return ('invalid_grid_raw',None)
   w0.append(lo)
   if lo!=hi:free.append(len(w0)-1);caps.append(sub(hi,lo))
  return (len(free),(tuple(w0),tuple(free),tuple(caps)))
@lru_cache(None)
def check(E,V,b,fs,for1,packed,support):
 n,z=gr(E,V,b,fs,for1,packed)
 if not z:return n,None
 w,F,C=z;d=len(F)
 def dot(a):return sumq(mul((x,0),y)for x,y in zip(a,w)if x)
 R=[[(A[j][i],0)for i in F]+[neg(dot(A[j]))]for j in range(30)]
 out=[R[j]for j in range(30)if not support>>j&1]
 p,U0=ref(out)
 if d in p:return('no physical balance outside',d),None
 z=[j for j in sc(support)if len(ref(out+[R[j]])[0])==len(p)]
 if z:return('false zero required at failed row',d,len(z)),None
 return ('passes affine residual',d,len(p)),(w,F,C,p,U0,R)
def run():
 hist=Counter();L=[]
 for ig,b,a,q,j,F0,F1,Z in json.loads((P/'t10_44_after_exact_grid.json').read_text()):
  E=tuple(map(tuple,g[ig][0]));V=D[E,tuple(Z)];ans=[]
  for F,own,other in [(F0,a,q),(F1,q,a)]:
   ii=[]
   for fs,D0,pack in F:
    status,z=check(E,V,b,tuple(fs),own^D0,tuple(map(tuple,pack)),other|(1<<j));hist[status]+=1
    if z:ii.append((fs,D0,pack))
   ans.append(ii)
  if all(ans):L.append((ig,b,a,q,j,*ans,Z))
 print('physical 2×2 true-residual charts',dict(hist),'remaining pair cases',len(L),flush=True)
 (P/'t10_44_physical_residual_cases.json').write_text(json.dumps(L,separators=(',',':'))+'\n')
if __name__=='__main__':run()
