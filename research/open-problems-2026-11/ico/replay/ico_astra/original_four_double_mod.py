"""Necessary projective-span sieve for genuine four-point defects of kernel dimension two. All modular projective directions are allowed, including special branches. Then exact signed-disjoint cap including shared native endpoints. The mod-p point is merely a nonzero witness to low rank of the stack, not a reduction of the unknown real slope."""
from original_small_defect import h,A,SS,catalog,subprocess,os,Counter
from original_balanced_real import ref,ker
from polar_threelevel_pencils import mul,div,sub,add,sumq,Q,O
from math import gcd,lcm
from itertools import product
from collections import defaultdict
from functools import lru_cache
import sys,json,numpy as np
def setup(d):
 I=[j for j in range(30)if j not in d];aa=[A[j]for j in I];data=' '.join(map(str,[len(aa),*(x for r in aa for x in r)]))+'\n';q=subprocess.run(['/tmp/ico_gdd_coords'],input=data,text=True,check=True,capture_output=True);n,_,_,*s=map(int,q.stdout.split());assert len(s)==33*n;R={}
 for j in range(n):
  m,*v=s[33*j:33*j+33];assert m==sum(1<<i for i,x in enumerate(v)if x>0)and min(v)>=0 and all(sum(x*y for x,y in zip(v,r))==0 for r in aa);R[m]=(v,sum(x*y for x,y in zip(v,A[d[0]])))
 H0=[[(Q(x),Q(0))for x in r]for r in A];Hd=list(zip(*ker([H0[j]for j in I])));cols=ref(SS)[0];P=[[r[j]for j in cols]for r in SS];piv=ref([list(a)+list(b) for a,b in zip(P,Hd)])[0];X=[[(list(a)+list(b))[k]for k in piv]for a,b in zip(P,Hd)];assert piv[:4]==list(range(4))and len(piv)==9
 ix=ref(list(zip(*X)))[0];coords={}
 for m,(v,_)in R.items():
  w=[(Q(x),Q(0))for x in v];kk,gg=ref([X[i]+[w[i]]for i in ix]);co=[r[-1]for r in gg];assert kk==list(range(9))and all(sumq(mul(x,y)for x,y in zip(row,co))==z for row,z in zip(X,w));coords[m]=co[4:]
 YY,n2,_=catalog(d,'/tmp/ico_gam_dd_rank');assert n==n2;faces=[]
 for r,c in YY:
  m=sum(1<<i for i,j in enumerate(I)if c>>j&1)
  if m.bit_count()<2:continue
  rr=[(b,ds)for b,(v,ds)in R.items()if not b&~r];sig=(any(v>0 for b,v in rr),any(v<0 for b,v in rr))
  if not any(sig):continue
  # Faces may contain further failed marks whose nonzero residual is transverse to this distinguished coordinate. The resulting superset remains valid.
  ks=ker([coords[b]for b,ds in rr]);faces.append((m,sig,ks))
 print('four native',d,'genuine H_D rank9',n,'rays, faces and projected dims',len(faces),dict(Counter(5-len(k)for m,sg,k in faces)),flush=True);return faces
def mod(row,p,phi):
 den=lcm(*(t.denominator for z in row for t in z));raw=[int(t*den)for z in row for t in z];v=gcd(*raw);return [(x//v+phi*(y//v))%p for x,y in zip(raw[::2],raw[1::2])]
def clust(d,faces,p,phi):
 assert (phi*phi-phi-1)%p==0
 X=np.array([(0,)*i+(1,)+y for i in range(5)for y in product(range(p),repeat=4-i)],dtype=np.int64);C=[[set(),set()]for x in X]
 for m,sg,eq in faces:
  if m.bit_count()<3:continue
  A=np.array([mod(row,p,phi)for row in eq],dtype=np.int64);valid=np.flatnonzero(np.all(X@A.T%p==0,axis=1))if eq else range(len(X))
  for j in valid:
   if sg[0]:C[j][0].add(m)
   if sg[1]:C[j][1].add(m)
 def key(s):return tuple(sorted(s))
 cnt=Counter((key(a),key(b))for a,b in C)
 @lru_cache(None)
 def pack(masks):
  if not masks:return 0
  # Real clusters can shrink from a recorded admissible mask; greedily deleting every hit would not upper-bound a packing of their subsets.
  # A family with overlap C=C1∩C2 may assign each common edge to just one block. Every chosen block pays 2, hence bound max_{families}(|union|-2*#blocks).
  ms=sorted({a for a in masks if not any(a!=b and not(a&~b)for b in masks)},key=int.bit_count,reverse=True)
  states={0:0}
  for m in ms:
   nx=states.copy()
   for a,k in states.items():
    y=a|m
    if (m&~a).bit_count()>=3 and k+1<nx.get(y,100):nx[y]=k+1
   states=nx
  return max(a.bit_count()-2*k for a,k in states.items())
 worst=0;bad=[];dist=Counter()
 for (a,b),n in cnt.items():
  z=pack(a)+pack(b);worst=max(worst,z);dist[z]+=n
  if z>=22:bad.append((a,b,n,z))
 print('projective',len(X),'type systems',len(cnt),'two signed excess max',worst,'survive 19',len(bad),'represent',sum(t[2]for t in bad),'capacity histogram',dict(sorted(dist.items())),flush=True)
 return bad
if __name__=='__main__':
 d=tuple(map(int,sys.argv[1].split('_')));faces=setup(d);bad=clust(d,faces,11,4)
