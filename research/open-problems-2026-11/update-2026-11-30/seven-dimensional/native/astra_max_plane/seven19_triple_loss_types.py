"""All labelled target spectra when a perfect matching and an additional sheet die. Any one of 6414 Walsh spectra that fails this four-bin transport is excluded in the extra-death case for ALL five-cut seven-dimensional graphs with three disjoint true cuts. Loose: each row may realize each projected role without regard to other rows. Exact 4D type follows the separate all-real 180-system classification."""
from pathlib import Path
from itertools import combinations
from functools import cache
from collections import Counter
import numpy as np,sys
from seven19_layers import signatures

def check(tab,spec,marked=True):
 H=signatures();I=[tuple(map(int,l.split()[:4]))for l in Path(tab).read_text().splitlines()];lines=Path(spec).read_text().splitlines();h=[tuple(tuple(map(int,z.split(':')))for z in s.split('|')[1].split())for s in lines];seen={j for f in h for j,n in f};sides=np.array([[int(i in v)for i in range(5)]for k in(1,2)for v in combinations(range(5),k)],dtype=np.int16);PS=[];P2=[]
 for ed in combinations(combinations(range(8),2),3):
  used=set(x for e in ed for x in e)
  if len(used)<6:continue
  part=[*ed,*[(i,)for i in range(8)if i not in used]];PS.append([[j in ss for j in range(8)]for ss in part]);P2.append(ed)
 M=np.array(PS,dtype=np.int16);P2=np.array(P2);assert len(M)==420;masks={}
 for idx in seen:
  m=0
  for d,*v in H[I[idx]]:
   a=np.array(v,dtype=np.int16);q=M@a;ss=np.sort(q,axis=1);vct=(a>0).sum();empt=~np.any(q@sides.T==d,axis=1);true=np.all(ss==[0,0,0,d,d],axis=1);f=(a[P2[:,:,0]]+a[P2[:,:,1]]);null=(a==0).sum()-(a[P2[:,:,0]]==0)-(a[P2[:,:,1]]==0)+(f==0);num=(a==d).sum()-(a[P2[:,:,0]]==d)-(a[P2[:,:,1]]==d)+(f==d);pay=np.any((null==5)&(num==2),axis=1);A0=np.all(ss==[-d,0,d,d,d],axis=1)&~pay;P0=np.all(ss==[-2*d,d,d,d,d],axis=1)&~pay
   for z in range(3):m|=(1<<z) if np.any(true&pay&((q[:,:3]==d).sum(axis=1)==z))else 0
   for z in range(4):m|=(1<<(3+z))if np.any(A0&(((q[:,:3]==0).any(axis=1).astype(int)+2*(q[:,:3]==-d).any(axis=1).astype(int))==z))else 0
   for z in range(2):m|=(1<<(7+z))if np.any(P0&((q[:,:3]==-2*d).any(axis=1)==z))else 0
   m|=(1<<9)if np.any(empt&~pay)else 0
  masks[idx]=m
 from four15_real_templates import run,E as E4,C as C4
 U=run();S=[1,2,4,8,15];templates=set()
 for perm in __import__('itertools').permutations(range(5)):
  Mset={v for v in range(5)if perm[v]<3};
  for row in U:
   t=[9];L=[sum(v in Mset for v in x)for x in E4]+[sum(v in Mset for v in E4[0])];L.remove(2);L.remove(2);t+=L
   for h0 in row:
    non=[i for i,x in enumerate(S)if not(h0>>x&1)]
    if len(non)==1:t.append(7+(non[0]in Mset))
    else:
     zz=next(i for i in non if sum(h0>>(S[i]^S[j])&1 for j in range(5)if j!=i)==3);nn=next(i for i in non if i!=zz);t.append(3+(zz in Mset)+2*(nn in Mset))
   templates.add(tuple(t.count(i)for i in range(10)))
 subsets=np.arange(1,1024,dtype=np.int32);ex=np.stack([(subsets>>k)&1 for k in range(10)],axis=0);dem=np.array(sorted(templates),dtype=np.int16)@ex;surv=[]
 for i,f in enumerate(h):
  ct=sum(n*((masks[j]&subsets)!=0).astype(np.int16)for j,n in f)
  if np.any(np.all(ct>=dem,axis=1)):surv.append(i)
 print('extra-death all-labelled template roles',len(seen),'normals',sum(len(H[I[j]])for j in seen),'template histogram types',len(templates),'retain',len(surv),'of',len(h),flush=True);return surv
if __name__=='__main__':
 import json
 s=check(sys.argv[1],sys.argv[2]);
 if len(sys.argv)>3:Path(sys.argv[3]).write_text(json.dumps(s))
