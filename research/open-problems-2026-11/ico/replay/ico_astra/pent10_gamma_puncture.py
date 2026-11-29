"""A one-row-punctured joint nonnegative-height cone. Physical six-set certificates, or conservative supersets, are proved with EXACT rational weights for all 10 labels allowed. Rotations may move a physical failure mask but NEVER assume the unknown lift is equivariant."""
from pathlib import Path
import sys,os,json,subprocess,random
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')];O=h/'pent10_fivefour';from fractions import Fraction as F
from itertools import combinations
from collections import Counter
from math import lcm
from reflection_search import fs,G
from gamma_fast_verify import A,B,E
import gamma_dd_census as g
D0=set(fs[0]);ground=set(range(30))-D0;stabilizer=[z[32:]for z in G if z[0]==0];assert len(stabilizer)==10
keep=[p for p,(i,j)in enumerate(E)if i!=0]
def catalog(d,rev=False):
 H=[r for j,r in enumerate(A)if j not in (*D0,*d)];v=subprocess.run(['/tmp/ico_gam_dd_rank' if rev else '/tmp/ico_gam_dd'],input=' '.join(map(str,[len(H),*(v for r in H for v in r)]))+'\n',capture_output=True,text=True,check=True);nr,mx,_,*L=map(int,v.stdout.split());assert 1 in L and len(L)==nr and all(r==1 or not(r&1)for r in L);L=sorted(r for r in L if not(r&1));M=[sum(1<<i for i,r in enumerate(L)if r>>j&1)for j in range(32)];m=(1<<len(L))-1
 z=[m&~sum([])for _ in range(30)]
 for j,x in enumerate(B):
  for i in range(32):
   if x>>i&1:z[j]&=~M[i]
 hits={m};Q=[m];Y=set()
 while Q:
  u=Q.pop()
  for w in z:
   t=u&w
   if t and t not in hits:
    hits.add(t);Q.append(t);r=sum(1<<i for i in range(32)if M[i]&t);c=sum(1<<j for j,y in enumerate(B)if not(y&r));assert c;Y.add((r,c))
 return sorted(Y),len(L)
def cert(d,p,rev=0):
 Y,n=catalog(d,rev)
 if p.exists():X=json.loads(p.read_text());w=[(i,F(x))for i,x in X['weights']]
 else:
  import numpy as np
  from scipy.optimize import linprog
  from scipy.sparse import csc_matrix
  rows=np.asarray(Y,dtype=np.uint64);em=((rows[:,0]>>g.er[keep])&(rows[:,1]>>g.ec[keep])&1).astype(np.uint8);assert np.all(em.sum(axis=1)>0);_,ix0=np.unique(np.packbits(em,axis=1),axis=0,return_index=True)
  r=linprog(np.ones(len(Y)),A_ub=-csc_matrix(em[ix0].astype(float)),b_ub=-np.ones(len(ix0)),bounds=(0,None),method='highs',options={'threads':1});assert r.success
  w=[(keep[int(ix0[i])],F(round(float(x)*10000000),10000000))for i,x in enumerate(-r.ineqlin.marginals)if round(float(x)*10000000)>0]
 q=g.audit(Y,w);t=dict(weights=[(i,str(v))for i,v in w],q=str(q),rays=n,rects=len(Y));assert not p.exists()or json.loads(p.read_text())==json.loads(json.dumps(t))
 if not p.exists():p.write_text(json.dumps(t,separators=(',',':'))+'\n')
 return q
def replay():
 from pent10_pentline_physical import positions
 import time
 L=positions();p=O/'gamma_pentline';open0=[];i0=0;seen=set()
 for t in range(10000):
  for i,d in enumerate(L):
   if i in seen:continue
   f=p/('_'.join(map(str,d))+'.json')
   if not f.exists():continue
   q=cert(d,f,1);seen.add(i);i0+=1
   if q<=10:open0.append(i)
  print('physical opposite ray enumeration + integer quota checks',len(seen),'/',len(L),'weak',len(open0),flush=True)
  if len(seen)==len(L):break
  time.sleep(2)
 assert len(seen)==len(L);print('PASS native geometric position certificates independently checked all',len(seen),'weak',open0,flush=True)
def sample(n,sh):
 r=random.Random(83901+n*10+sh);p=O/'gamma_pentsup';p.mkdir(exist_ok=True);cnt=Counter()
 for j in range(35):
  d=tuple(sorted(r.sample(sorted(ground),n)));d=min(tuple(sorted(g[i]for i in d))for g in stabilizer);q=cert(d,p/('_'.join(map(str,d))+'.json'));st='BOUND' if q>10 else 'WEAK';cnt[st]+=1
  print('Done',len(d),j,q,st,flush=True)
 print('SAMPLE',n,cnt,flush=True)
if __name__=='__main__':
 if len(sys.argv)==1:replay()
 else:sample(*map(int,sys.argv[1:]))
