"""Cold check of native no-chord theorem. Independently enumerate all integer layer frequencies from native sheets and integer inequalities, regenerate 203 subspace cut-cost rows, replay exact branch/prices. Numerical solvers not called."""
from five17_cycle_typed import make
from five17_cycle_support_runner import reps,cy,P
from seven19_orbit_proof import test
from five7_cut_frontier import gen
from itertools import combinations
from pathlib import Path
import numpy as np,json,gzip,sys
T=P/'certificate_examples'/'five17_no_chord_cycle_prices.json.gz'
def valid_counts(c):
 A,C,H=gen();lev=np.array([min(s.bit_count(),6-s.bit_count()) for s in range(1,32)]);W=np.eye(3,dtype=int)[lev-1];T=sorted(set(map(tuple,(A@W)[~C.astype(bool)])));Wts=np.array([[1,0,0],[0,1,0],[0,0,1],[1,1,1],[3,2,3],[5,2,1],[0,1,1],[2,1,3],[1,2,3]],dtype=int);S=np.array(T)@Wts.T;M=np.maximum.accumulate(S[::-1],axis=0)[::-1];R=np.array((6,15,10))*7-np.array((2,8,6))*c;ans=set();q=[]
 def rec(i,n,r,s):
  if not n:
   if r.max()<=0:ans.add(tuple(q));return
   return
  if i==len(T)or any(r>n*M[i]):return
  for j in range(n+1):
   if j and sum(T[i])<12 and s+j>min(2*c-10,3*c-17):break
   if j:q.append((T[i],j))
   rec(i+1,n-j,r-j*S[i],s+(j if sum(T[i])<12 else 0))
   if j:q.pop()
 rec(0,17-c,R@Wts.T,0);return ans

def run(src=None):
 if src:
  src=Path(src);D={}
  for i,s in enumerate(reps()):
   dr=src/f'r{i}';J=json.loads((dr/'geometry.json').read_text());L=[json.loads((dr/f'case{k:04d}.json').read_text())for k in range(len(J['profiles']))];assert all(z['st']=='NO'for z in L);D[','.join(''.join(map(str,e))for e in s)]=[z['tree']for z in L]
  with gzip.open(T,'wt',compresslevel=9)as fp:json.dump(D,fp,separators=(',',':'))
 D=json.load(gzip.open(T,'rt'));nc={};m0=0;nd=0
 for i,s in enumerate(reps()):
  c=6+len(s);J,*rest=make(list(cy)+list(s));nt=','.join(''.join(map(str,e))for e in s);Q=D[nt];assert len(Q)==len(J['profiles']);tab=json.loads((P.parent/f'astra_cube6/small/sig5-7-17-{c}.json').read_text())['types'];seen={tuple(sorted((tuple(tab[i]),n)for i,n in p))for e,p in J['profiles']};nc.setdefault(c,valid_counts(c) if c not in nc else None);assert seen==nc[c],(c,len(seen),len(nc[c]));num=sum(test(J,k,x)for k,x in enumerate(Q));m0+=len(Q);nd+=num;print('verified',i,c,len(Q),num,flush=True)
 print('PASS all marked cycle-only 5D17/7 cases: 6 cuts uses the separate exact classification, all 7–12 cases:',m0,'profiles',nd,'proof nodes',flush=True)
if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else None)
