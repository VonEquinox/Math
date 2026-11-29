"""This one-replacement calculation quantifies over ALL real hyperplanes via rational affine linear systems, no candidate event or maximalization needed."""
from pathlib import Path
from collections import Counter
import sympy as sp,sys,json,math
p=Path(__file__).resolve().parent;S=p.parents[1]/'height_spectrum';V=[tuple(s>>i&1 for i in range(6))for s in range(64)];q=3
def yes(r,v):return sum(t*x for x,t in zip(V[v],r[1:]))==r[0]
for h in(0,3,5):
 rows=[tuple(map(int,l.split()))[:7] for l in(S/f'h{h}.txt').read_text().splitlines()[1:]];hits=[sum(yes(r,v)for r in rows) for v in range(64)];assert hits[q]==h
 cnt=Counter()
 for j,r in enumerate(rows):
  A=[s for s in range(1,64)if s!=q and hits[s]==13 and yes(r,s)]
  C=sp.Matrix([V[s]for s in A]);k=C.rank();aug=sp.Matrix([V[s]+(1,)for s in A]);assert aug.rank()==k
  if yes(r,q):continue
  E=sp.Matrix([V[s]for s in A+[q]]);F=sp.Matrix([V[s]+(1,)for s in A+[q]]);cnt[(k,E.rank(),F.rank())]+=1
  if F.rank()!=E.rank():continue
  sol=sp.linsolve((E,sp.ones(len(A)+1,1)));sol=next(iter(sol));b=tuple(sp.Rational(e.subs({u:0 for u in e.free_symbols}))for e in sol);d=sp.ilcm(*[u.q for u in b]);B=(int(d),*(int(d*u) for u in b));deck=list(rows);deck[j]=B;w=[sum(yes(t,v)for t in deck)for v in range(64)];assert w[q]==h+1 and min(w[v]for v in range(1,64)if v!=q)>=13
  fn=p/f'actual-affine-positive-h{h+1}.json';fn.write_text(json.dumps(dict(k=13,m=32,actual_h=h+1,planes=[[r[0],[*r[1:],2*r[0]-sum(r[1:])]]for r in deck],hits=w,fromr=j),separators=(',',':')));print('TRUE new height',h+1,j,flush=True)
 print('all single-row real replacements of height',h,'rank histogram',cnt,flush=True)
