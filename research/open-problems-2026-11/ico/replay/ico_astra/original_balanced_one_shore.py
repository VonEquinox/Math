"""If every native is tangent-eligible to one of p actual row sources, its facetwise pointwise minimum height is balanced. Ignore all inequality signs and bound how many original stars one arbitrary affine row can interpolate on a NONAFFINE balanced height; modular rank full seven rules out exact nonzero nullvector without ever reducing a real slope."""
from original_balanced_real import prep,ref,O
from collections import Counter
from pathlib import Path
import json
h=Path(__file__).resolve().parent
def data():
 S,B,H=prep(30);j=ref(S)[0];P=[[r[i] for i in j]for r in S];k=ref([q+list(m)for q,m in zip(P,H)])[0];assert k[:4]==list(range(4))and len(k)==7;M=[[r[i-4]for i in k[4:]]for r in H];return [P[i]+M[i]for i in range(32)],[[f for f in range(32)if S[f][j]==O]for j in range(30)]
def run(p,phi):
 R,I=data();q=lambda t:(t.numerator*pow(t.denominator,-1,p))%p
 F=[tuple((q(a)+phi*q(b))%p for a,b in row)for row in R];assert(pow(phi,2,p)-phi-1)%p==0
 def basis(B,L):
  d={next(i for i,x in enumerate(r)if x):list(r)for r in B}
  for rr in L:
   v=list(rr)
   for i,b in sorted(d.items()):
    if v[i]:
     t=v[i];v=[(x-t*y)%p for x,y in zip(v,b)]
   j=next((i for i,v in enumerate(v)if v),None)
   if j is None:continue
   z=pow(v[j],-1,p);v=[k*z%p for k in v]
   for i,b in d.items():
    if b[j]:
     t=b[j];d[i]=[(x-t*y)%p for x,y in zip(b,v)]
   d[j]=v
   if len(d)==7:return None
  return tuple(tuple(d[i])for i in sorted(d))
 stars=[[F[i]for i in r]for r in I];todo=[()];seen={()};out={}
 while todo:
  B=todo.pop();J=0
  for i,R0 in enumerate(stars):
   L=basis(B,R0)
   if L==B:J|=1<<i
   elif L is not None and L not in seen:seen.add(L);todo.append(L)
  if J.bit_count()>=2:out[J]=max(out.get(J,0),len(B))
 counts=Counter(v.bit_count()for v in out);print('all seven-coordinate balanced source-contact flats',p,phi,'closed spans',len(seen),'native extent sizes',sorted(counts.items()),'max',max(counts),flush=True)
 return set(out)
if __name__=='__main__':
 U=run(251,next(t for t in range(251)if (t*t-t-1)%251==0));print('max masks',[(x,x.bit_count())for x in U if x.bit_count()==max(y.bit_count()for y in U)],flush=True)
