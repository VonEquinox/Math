"""At the sharp actual balanced-section size no unused vertex is possible: otherwise the rest give a smaller balanced factorization. Thus its whole height image lies in the cone of the actual canonical endpoints. Every dual facet of this finite cone is valid on the real four-section and extends to the eleven-source outer by Farkas. Do not use with unspent vertices."""
from original_balanced_low_endpoint import run,canon,h
from original_balanced_real import data0,ref,ker
from polar_threelevel_pencils import O,sign,neg,mul,sumq,div,Q
from itertools import combinations
import json
def make():
 S,_=data0();out,R=run()
 for idx,orb,w in R:
  b,z,V,E,cc=out[idx];ii=ref(V)[0];assert len(ii)==5;X=[tuple(v[i]for i in ii)for v in V];H={}
  for s in combinations(range(len(X)),4):
   k=ker([X[j]for j in s])
   if len(k)!=1:continue
   u=k[0];r=[sumq(mul(a,b)for a,b in zip(u,x))for x in X];sg=set(map(sign,r))
   if 1 in sg and -1 in sg:continue
   assert sg!={0}
   if -1 in sg:u=tuple(map(neg,u));r=list(map(neg,r))
   y=sum(1<<i for i,a in enumerate(r)if a==O);u=canon(u) if sign(next(x for x in u if x!=O))>0 else tuple(map(neg,canon(u)));assert y not in H or H[y]==u;H[y]=u
  C=[V[j] for j in sorted(cc)]+list(zip(*S));Z=[[sumq(mul(x,v[i])for x,i in zip(u,ii))for v in C]for y,u in sorted(H.items())];assert all(sign(a)>=0 for t in Z for a in t);fp=h/f'original_balanced_truecore{w}_mother.json';fp.write_text(json.dumps(dict(B=[[[str(a),str(b)]for a,b in t]for t in Z],w=w,core=len(cc),ix=ii,facets=list(sorted(H))))+'\n');print('PASS exact intrinsic mother facets and mandatory endpoint/native columns at physical tightness, model width',w,'matrix',len(Z),len(C),'zeros',sum(a==O for r in Z for a in r),flush=True)
if __name__=='__main__':make()
