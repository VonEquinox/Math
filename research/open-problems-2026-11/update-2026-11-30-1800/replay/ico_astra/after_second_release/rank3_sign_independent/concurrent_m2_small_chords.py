"""Common quotient difference for two/three exact four-slot smalls, m=2."""
from pathlib import Path
from itertools import combinations, permutations
from collections import Counter
import json

P=Path(__file__).resolve().parent
A={'__file__':str(P/'concurrent_m1_chords.py')}
exec((P/'concurrent_m1_chords.py').read_text().split('\nF={',1)[0],A)
V=A['V'];K=A['K'];add=A['add'];sub=A['sub'];mul=A['mul'];zero=A['zero']
sign=A['sign'];cross=A['cross'];dot=A['dot'];paircode=A['paircode'];coflow=A['coflow']
pts=tuple(((1,0),*x)for x in V)
pairs=tuple(combinations(range(30),2))
def mask(S):return sum(1<<q for q in S)
def det3(A):
 a,b,c=A
 return dot(cross(a,b),c)
def det4(A):
 r=zero
 for i,z in enumerate(A[0]):
  if z==zero:continue
  w=mul(z,det3(tuple(tuple(x for j,x in enumerate(t)if j!=i)for t in A[1:])))
  r=add(r,w)if i%2==0 else sub(r,w)
 return r
E=tuple(tuple((int(i==j),0)for i in range(4))for j in range(4))
def intersection(a,b):
 i,j=a;k,l=b
 for T in E:
  a=det4((pts[j],pts[k],pts[l],T))
  if a==zero:continue
  b=det4((pts[i],pts[k],pts[l],T))
  assert a!=zero and b!=zero and sign(a)==sign(b)
  return tuple(sub(mul(a,x),mul(b,y))for x,y in zip(pts[i],pts[j]))
 raise AssertionError()
def outside(e,p):
 i,j=e
 q=next(t for t in range(1,4)if pts[i][t]!=pts[j][t])
 a=pts[i];b=pts[j]
 d=sub(a[q],b[q])
 u=sub(p[q],mul(p[0],b[q]))
 v=sub(mul(p[0],a[q]),p[q])
 if sign(u)*sign(v)>=0:return False
 return all(mul(x,d)==add(mul(y,u),mul(z,v))for x,y,z in zip(p,a,b))
Y0=set();Z0=set();W0=set();st=Counter()
for i,a in enumerate(pairs):
 for b in pairs[i+1:]:
  if paircode(a,b)!=2:continue
  st['two disjoint coplanar noncrossing chords']+=1
  if not coflow(a,b):continue
  st['after two-class coflow']+=1
  u=intersection(a,b);assert outside(a,u)and outside(b,u)
  for c in pairs:
   if set(c)&(set(a)|set(b)):continue
   if not coflow(a,b,c):continue
   W0.add((mask(c),mask(a),mask(b)))
   W0.add((mask(c),mask(b),mask(a)))
   if c<b:continue  # do not duplicate unordered all-three intersection catalogue
   if outside(c,u):
    Y0.add(tuple(sorted(map(mask,(a,b,c)))))
print('m2 two-/three- chord same-source necessary',dict(st),'two tied plus third',len(W0),'three tied',len(Y0),flush=True)
# Broad ungated three-class coflow for mixed-332 done by C++ tuple search, not here.
Z0={t for a in Y0 for t in permutations(a)}
print('ordered all-three common chord triples',len(Z0),flush=True)
(P/'concurrent_m2_small_chords.json').write_text(json.dumps([sorted(Z0),sorted(W0)],separators=(',',':'))+'\n')
