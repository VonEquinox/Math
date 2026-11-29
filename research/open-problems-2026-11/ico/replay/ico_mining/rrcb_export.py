"""Write exact refined rectangle coverage integer inputs for companion verifier."""
from residual_rrcb import *
from itertools import combinations
from pathlib import Path
import argparse

def export(d_case):
 for d,B,C,S,_ in smaller_screen():
  if (d_case,B) not in {(2,393967375),(4,121308943)}:continue
  if d!=d_case:continue
  rect=rects(S)
  M={}
  for i,row in enumerate(S):
   for j,v in enumerate(row):
    if v!=O:M[i,j]=sum(1<<k for k,(r,c) in enumerate(rect) if r>>i&1 and c>>j&1)
  P=M.values()
  two={p|q for (i,j),(k,l) in combinations(M,2)
       if i!=k and j!=l and sign(sub(mul(S[i][j],S[k][l]),mul(S[i][l],S[k][j])))>0
       for p,q in [(M[i,j],M[k,l])]}
  def mini(masks):
   a=[]
   for s in sorted(set(masks),key=lambda x:(x.bit_count(),x)):
    if not any(x&s==x for x in a):a.append(s)
   return a
  two=mini(two)
  one=[s for s in mini(P) if not any(x&s==x for x in two)]
  cons=sorted([(s,1) for s in one]+[(s,2) for s in two],key=lambda x:(x[0].bit_count(),-x[1],x[0]))
  with (here/f'rrcb_input_cost{d}.txt').open('w') as w:
   print(len(rect),len(cons),11-d,file=w)
   for s,k in cons:
    a=[i for i in range(len(rect)) if s>>i&1]
    print(k,len(a),*a,file=w)
  return
if __name__=='__main__':export(int(__import__('sys').argv[1]))
