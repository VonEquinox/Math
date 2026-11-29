'''Independent replay of six explicit actual numeric rank-one underestimators and their H3-orbit averaged fractional cover of every positive target cell. No floating point, LP or 13,482-class enumeration needed in verification.'''
from positive_orbits import *
from construct_ico import U
from fractions import Fraction as Q
from collections import defaultdict,Counter
from functools import cmp_to_key
import json,sys
def addq(it):
 s=O
 for x in it:s=(s[0]+x[0],s[1]+x[1])
 return s
def pop(x):return [i for i in range(32)if x>>i&1]
def extract():
 import numpy as np
 raw=json.loads((here/'tight_star_primal.json').read_text());rr=np.load(here/'rectangle_orbit_counts.npz')['reps'];out=[]
 for k in raw['patterns']:
  ix=k['raw_index'];w=Q(k['weight']);x=ix
  for A,B,sz in rr:
   A,B=int(A),int(B);rows=pop(A);cols=pop(B)
   if x>=len(rows)+len(cols):x-=len(rows)+len(cols);continue
   a=rows[x]if x<len(rows)else cols[x-len(rows)];t='r'if x<len(rows)else'c';out.append({'A':A,'B':B,'anchor_type':t,'anchor_index':a,'weight':str(w)});break
  else:raise AssertionError(ix)
 (here/'tight_star_six_explicit.json').write_text(json.dumps({'total':str(Q(*map(int,raw['total']))),'patterns':out},indent=1)+'\n')
def main():
 X=json.loads((here/'tight_star_six_explicit.json').read_text());weights=defaultdict(Q);total=Q(0);S=load(False);minimum=lambda x:min(x,key=cmp_to_key(lambda a,b:sign(sub(a,b))))
 for p in X['patterns']:
  rows=pop(p['A']);cols=pop(p['B']);a=p['anchor_index'];w=Q(p['weight']);total+=w
  if p['anchor_type']=='r':
   V={j:S[a][j]for j in cols};A={i:minimum([div(S[i][j],V[j])for j in cols])for i in rows}
  else:
   A={i:S[i][a]for i in rows};V={j:minimum([div(S[i][j],A[i])for i in rows])for j in cols}
  for i in rows:
   for j in cols:
    v=mul(A[i],V[j]);assert sign(v)>0 and sign(sub(S[i][j],v))>=0
    val=1+(v==S[i][j])
    for g in G:weights[(g[i],g[32+j])]+=w*val/120
 assert total==Q(X['total'])and total<11;P={(i,j)for i in range(32)for j in range(30)if S[i][j]!=O};assert set(weights)==P and min(weights.values())>=2
 print('Verified exactly at all',len(P),'positive entries: six explicit rank-one underestimator H3-orbits, positive rational total weight',str(total),'pointwise min(degree+true-saturation)',str(min(weights.values())),'. Entire fractional private-only tight-set cover LP ≤',float(total),', cannot prove 12.')
if __name__=='__main__':
 if len(sys.argv)>1:extract()
 main()
