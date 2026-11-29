"""Chart-free enumeration of the finite attainable actual traces which, upon identifying at least one given genuine edge, become a genuine folded cut. Includes singular/nonmaximal shadows. Each new row has 2-tuple [u,1-u] plus an outside 1, or [u,-u] plus two outside 1's; only u in {-1,0,1,2} can alter its trace from generic, after d=1 scaling."""
from itertools import permutations,combinations
from pathlib import Path
import numpy as np,sys,json
from seven19_graph_transfer import forbidden_fold
E=list(combinations(range(8),2));E7=list(combinations(range(7),2));pts=list(range(1,128));X=np.array([[s>>i&1 for i in range(8)]for s in pts],dtype=np.int16)
def gen(gs):
 m=sum(1<<E.index(e)for e in gs);forb=forbidden_fold(m);true_masks={sum(1<<s for s in pts if (s>>i^s>>j)&1)for i,j in E};F=[];old=[];cuts=[];cs=[];ps=[]
 for a,b in gs:
  diag=sum(1<<s for s in pts if (s>>a^s>>b)&1==0);F.append(diag);blocks=[(i,)for i in range(8)if i not in(a,b)]+[(a,b)];mp={v:j for j,bl in enumerate(blocks)for v in bl};ed={tuple(sorted((mp[i],mp[j])))for i,j in gs if(a,b)!=(i,j)};old.append(sum(1<<E7.index(e)for e in ed));C={diag&sum(1<<s for s in pts if(s>>blocks[i][0]^s>>blocks[j][0])&1):k for k,(i,j)in enumerate(E7)};cuts.append(C)
 for d1,d2 in combinations(F,2):forb.append(d1&d2)
 R={}
 for a,b in gs:
  O=sorted(set(range(8))-{a,b})
  for num in(1,2):
   for extra in combinations(O,num):
    for u in(-2,-1,0,1,2,3,4,6): # d=2; half/some generic integers plus exceptional ±1,0,1,2 as ratios
     y=[0]*8;y[a]=u;y[b]=(2 if num==1 else 0)-u
     for j in extra:y[j]=2
     H=sum(1<<s for s in pts if sum(y[i]for i in range(7)if s>>i&1)==2)
     if H in true_masks or any(not(H&f)for f in forb):continue
     v=[c.get(H&h,-1)for c,h in zip(cuts,F)];assert any(k>=0 for k in v);R[H]=(tuple(v),tuple(y))
 return old,R
def main(ids):
 for id in ids:
  m=int(id);gs=[e for j,e in enumerate(E)if m>>j&1];old,R=gen(gs);N=len(R);A=list(R.items());grp={}
  for h,(v,a) in A:
   k=sum(1<<j for j,q in enumerate(v)if q>=0);grp.setdefault(k,[]).append((h,v))
  print('graph',m,'all',N,'two+',sum(len(v)for k,v in grp.items()if k.bit_count()>=2),'all nonempty trigger patterns',dict(sorted((k,len(v))for k,v in grp.items())),flush=True)
if __name__=='__main__':main(sys.argv[1:])
