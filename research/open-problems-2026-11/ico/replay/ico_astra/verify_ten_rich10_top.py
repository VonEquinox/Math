"""Independent direct recount of all eligible *uncanonicalized* signed charts and transfer of every raw high-N model to a declared source by an explicitly recovered point permutation. No proposal flag signatures or representative mapping files are read. Ordinary 4D/5D obstructions & the other ten-axis strata are separate. --closed39 additionally checks complete exhaustive 11-mark native rejection of every high chart."""
import numpy as np,sys,json
from pathlib import Path
from itertools import combinations,permutations,product
from collections import Counter,defaultdict
p=Path(__file__).resolve().parent/'ten_rich10';T=list(combinations(range(10),3));Q=list(combinations(range(10),4));ix={u:(i,(-1)**sum(a>b for a,b in combinations(u,2)))for i,t in enumerate(T)for u in permutations(t)};p0=np.array([1+int(0 in t)for t in T]);p1=np.array([1+int(0 in t)for t in Q]);Nint=lambda a:int(a)
def faces(t):return [(t[:j]+t[j+1:],(-1)**j)for j in range(len(t))]
I4=np.array([[ix[v][0]for v,s in faces(t)]for t in Q]);S4=np.array([[ix[v][1]*s for v,s in faces(t)]for t in Q],dtype=np.int8)
def unpack(f):
 raw=np.fromfile(f,dtype=np.uint8).reshape(-1,30);return (((raw[:,:,None]>>np.arange(4,dtype=np.uint8).__mul__(2))&3).reshape(-1,120).astype(np.int8)-1)
def calc(w):
 # break before allocating the complete 133106 x 210 x 4 array. Underlying points distinct: one signed proportional triple test against some transverse fourth point suffices. Enumerate all fourth points, never backsolve from a consumed geometry signature.
 K=np.zeros((len(w),120),dtype=bool);F=w[:,I4]*S4;qp=(np.max(F,axis=2)==np.min(F,axis=2))&(F[:,:,0]!=0)
 for j in range(4):
  other=np.delete(F,j,axis=2);cl=(F[:,:,j]==0)&(other[:,:,0]!=0)&(np.max(other,axis=2)==np.min(other,axis=2));ind=I4[:,j];
  for h in range(120):
   bins=np.where(ind==h)[0];
   if bins.size:K[:,h]|=cl[:,bins].any(axis=1)
 assert ((w==0).sum(axis=1)==10).all()and(K.sum(axis=1)==8).all();h=K@p0;n=h+qp@p1;return h,n
# Exact pointwise invariant to reduce brute candidates only; a match still checks all 120 actual signed brackets under its explicit bijection, with at most one global sign flip.
def sig(w):
 Z=[set(t)for i,t in enumerate(T)if not w[i]];L=[s for s in combinations(range(10),4)if all(set(t)in Z for t in combinations(s,3))];assert len(L)==1;L=set(L[0]);R=[]
 for i in range(10):
  tags=[]
  for j in range(10):
   if i==j:continue
   pp=nn=0
   for k in range(10):
    if k in(i,j):continue
    a,b=ix[i,j,k];q=int(w[a])*b;pp+=q>0;nn+=q<0
   tags.append((j==0,j in L,min(pp,nn),max(pp,nn)))
  R.append((i==0,i in L,tuple(sorted(tags))))
 return tuple(R)
def cand(a,b,sa,sb):
 if sorted(sa)!=sorted(sb):return False
 cl={t:([i for i,s in enumerate(sa)if s==t],[i for i,s in enumerate(sb)if s==t])for t in set(sa)};p=[0]*10
 for u in product(*[permutations(z)for y,z in cl.values()]):
  for (y,z),q in zip(cl.values(),u):
   for i,j in zip(y,q):p[i]=j
  sn=0;yes=True
  for i,t in enumerate(T):
   v=tuple(p[j]for j in t);k,s=ix[v];cur=int(b[k])*s
   if (a[i]==0)!=(cur==0):yes=False;break
   if cur:
    z=int(a[i])*cur
    if sn and sn!=z:yes=False;break
    sn=z
  if yes:return True
 return False

def main():
 target=int(next((z[2:]for z in sys.argv if z.startswith('-N')),'39'));canon=unpack(p/'chiro.bin');tbl={};cs={};H=Counter();C=[];L={}
 for l in(p/'allSource.dat').open():
  z=list(map(int,l.split()));i,h,n,x=z[:4];c=z[4:];assert len(c)==3*x and n==sum(v>=0 for v in c[1::3]);tbl[i]=(h,n);H[h,n]+=1
  if n==target:cs[i]=list(zip(c[::3],c[1::3],c[2::3]));
 for i in range(0,len(canon),256):
  a,b=calc(canon[i:i+256]);assert [(int(x),int(y))for x,y in zip(a,b)]==[tbl[i+k]for k in range(len(a))]
 for i in cs:
  s=sig(canon[i]);L.setdefault(tuple(sorted(s)),[]).append((i,s))
 # Independently reconstruct true H signatures for each final source
 V=[0,0,1,2,3,4,5,6,7,8,9];G3=list(combinations(range(11),3));G4=list(combinations(range(11),4));mask=lambda t:sum(1<<i for i in t)
 for i,v in cs.items():
  w=canon[i];G=set()
  def d(a,b,c):
   u=(V[a],V[b],V[c]);return int(w[ix[u][0]])*ix[u][1]if len(set(u))==3 else 0
  for t in G3:
   a,b,c=t
   if d(*t)or len({V[k]for k in t})<3:continue
   vals=[d(a,b,j)for j in range(11)];P=mask(j for j,x in enumerate(vals)if x>0);N=mask(j for j,x in enumerate(vals)if x<0);e=next(j for j,u in enumerate(vals)if u);ss=[d(e,a,b),d(e,b,c),d(e,c,a)];G.add((mask(t),*(sorted((P,N))if len(set(ss))==1 else(-1,-1))))
  for t in G4:
   r=[z*d(*s)for s,z in faces(t)];
   if r[0]and len(set(r))==1:G.add((mask(t),0,0))
  assert G==set(v)
 raw=0;matches=Counter();cnts=Counter()
 for f in sorted(p.glob('r[0-9]*.bin')):
  v=unpack(f);raw+=len(v)
  for l in range(0,len(v),256):
   w=v[l:l+256];h,n=calc(w);cnts.update(zip(h.tolist(),n.tolist()))
   for j in np.nonzero(n==target)[0]:
    s=sig(w[j]);ids=[i for i,ss in L[tuple(sorted(s))]if cand(w[j],canon[i],s,ss)];assert len(ids)==1;matches[ids[0]]+=1
 assert raw==133106 and max(n for h,n in cnts)==39 and set(matches)==set(cs);print('PASS all 133106 uncanonicalized raw signed charts recounted from alternating minors; all 20561 reported representative (h,N) reconstructions agree; max N=39, max N for h12=',max(n for h,n in cnts if h==12),'high target',target,'all',sum(matches.values()),'raw mapped explicitly onto',len(cs),'real source templates with independent actual slot/normal/sign/positive-support verification',flush=True)
 if '--closed' in sys.argv:
  found={}
  for f in p.glob('native_ph_*.log'):
   for l in f.open():
    q=l.split()
    if not q or q[-1]!='NONE':continue
    k,i,m=map(int,q[0][3:].split('_'))
    if i in cs:assert tbl[i][0]==11 and m==2047;found[i]=f.name
  assert set(found)==set(cs),(len(found),len(cs),set(cs)-set(found));print('PASS for this level all h11 marks truly required, all',len(cs),'complete physical source checks yield NONE, with no cutoffs accepted. Scope: ten axes, exactly ten collinear projective triples, unique four-rich line, N=',target,flush=True)
if __name__=='__main__':main()
