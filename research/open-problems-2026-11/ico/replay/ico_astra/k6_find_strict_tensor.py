"""Seek an actual original source branching state with a *truly coupled* node potential: the span-relaxation annihilator contains no rank-one potential separated by any single scalar contraction (or at least no rank-one potential detects one of the candidate edges). Independent scan; full final proof rebuilt separately."""
from pathlib import Path
from itertools import combinations
from collections import Counter
from math import gcd,lcm
from functools import reduce
import json,sys,re,sympy as sy
p=Path(__file__).resolve().parent;t=p/'nine_true_top';M=json.load((t/'metricModels37.json').open());E=json.load((p/'ten_nine/k6Native.json').open())['edge'];x=sy.Symbol('x');COV=Counter()
def inputs():
 for z in t.glob('metricTrue37_*.trace'):
  for l in z.open():
   if not l.startswith('ACTUAL K6 JOINT METRIC FAIL'):continue
   v=l.split();tag=v[5];_,i,f=tag.split('_');k,ex,j,r=map(int,(v[7],v[9],v[12],v[15]));d={int(a):int(b)for z in v[17].strip(',').split(',')for a,b in[z.split(':')]};yield int(i),int(f),k,ex,j,r,d

def rows(N,D,j):
 def row(e,n):
  a,b=E[e];return tuple(((u==a)-(u==b))*v for u in range(5)for v in n)
 U=set();V={};eye=((1,0,0),(0,1,0),(0,0,1));
 for h,m in D.items():
  w=N[h]
  for e in range(30):
   if m>>e&1:
    if h==j:V[e]=row(e,w)
    else:
     for q in([w]if any(w)else eye):U.add(row(e,q))
 return U,V

def rank1_test(B):
 q=len(B);assert q in(1,2);mat=[sy.Matrix(5,3,v)for v in B];allM=list(combinations(range(5),2));CC=list(combinations(range(3),2));D=lambda a,i,j,k,l:a[i,k]*a[j,l]-a[i,l]*a[j,k];
 if q==1:return [B[0]]if all(D(mat[0],i,j,k,l)==0 for i,j in allM for k,l in CC)else[]
 a,b=mat;g=None
 for i,j in allM:
  for k,l in CC:
   p=D(a,i,j,k,l);r=D(b,i,j,k,l);v=a[i,k]*b[j,l]+b[i,k]*a[j,l]-a[i,l]*b[j,k]-b[i,l]*a[j,k];f=sy.Poly(p+v*x+r*x**2,x,domain=sy.QQ)
   if f:g=f if g is None else g.gcd(f)
   if g is not None and g.degree()==0:break
 ret=[]
 if g is None:return None # every linear combination is rank-one, no strictly tensor-only detection there.
 if g.degree():
  for sol in sy.solveset(g.as_expr(),x,domain=sy.S.Reals):ret.append(B[0]+sol*B[1])
 if all(D(b,i,j,k,l)==0 for i,j in allM for k,l in CC):ret.append(B[1]);return ret
 return ret

def go():
 seen=set();strict=[]
 for i,s,k,ex,j,r,d in inputs():
  if not ex or r<13:continue
  N=M[str(i)]['q'][k];U,V=rows(N,d,j);key=(tuple(sorted(U)),tuple(sorted(V.items())));
  if key in seen:continue
  seen.add(key);B=sy.Matrix(list(U)).nullspace();assert len(B)==15-r;one=rank1_test(B);COV[r,'all'if one is None else len(one)]+=1
  if one is None:continue
  untouched=[e for e,v in V.items()if not any(sum(a*b for a,b in zip(w,v))!=0 for w in one)]
  if not untouched:continue
  strict.append([i,s,k,ex,j,r,d,untouched]);print('STRICT',i,s,j,r,'no rank1 potentials',not one,'unseparated physical candidate edges',untouched,'native domains',d,flush=True)
 (t/'strictMetric37.json').write_text(json.dumps(strict,separators=(',',':')));print('PASS real rank-one node-potential audit on few distinct degree<=2 annihilators',dict(COV),'strict original branches',len(strict),flush=True)
if __name__=='__main__':go()
