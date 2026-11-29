"""Integer verification of the last few projected templates conditional on all 6,414 original Walsh multiplicity profiles. For a bipartite assignment chosen numerically, keep it ONLY if signed integer potentials certify its maximum exactly. Hall is tested by finite type subsets rather than a numerical solver."""
from pathlib import Path
import numpy as np,sys,json,itertools
from scipy.optimize import linear_sum_assignment
from seven19_survivor_pairtree import loadpair
from seven19_orbit_proof import test
def hall(a,m,G,occ):
 # Hall tightest when all identical copies in a chosen group participate.
 z=G[a]
 if not np.all(z.any(axis=0))or not np.all(z.any(axis=1)):return False
 for ss in range(1,(1<<len(a))-1):
  ids=[j for j in range(len(a))if ss>>j&1];count=int(np.sum(m[ids]));ub=int(occ[z[ids].any(axis=0)].sum())
  if count>ub:return False
 return True
def maxpaid(K):
 # int64 dual builds difference constraints on matched columns; scorer is never trusted without both primal value and a separately verified dual.
 a,p=linear_sum_assignment(K,maximize=True);assert np.array_equal(a,np.arange(len(K)));d=K[np.arange(len(K)),p];u=np.zeros(len(K),dtype=np.int64);A=K.astype(np.int64)-d[:,None];
 for it in range(len(K)+1):
  z=np.maximum(u,(u[p,None]+A).max(axis=0))
  if np.array_equal(u,z):break
  u=z
 alpha=d-u[p];assert np.all(alpha[:,None]+u[None,:]>=K)and int(alpha.sum()+u.sum())==int(d.sum());return int(d.sum())
def make(ty,dr):
 r=Path(dr);out=r/f'{ty}-T13-pairtrees';claim={};S=r/f'{ty}-T13-contingency';allY=json.loads if False else [json.load(open(f))for f in sorted((r/f'{ty}-T13-prices').glob('y*.json'))];Y=[];lookup={}
 for f in sorted(S.glob('*.json')):
  d=json.loads(f.read_text());ii=d['template'];tails={};correct=True
  for k in d['remaining']:
   a=out/f'{ii}-{k}.json'
   if not a.exists()or json.loads(a.read_text())['st']!='NO':correct=False;break
   tails[str(k)]=json.loads(a.read_text())['tree']
  if not correct:continue
  ys=[]
  for i,n in d['prices']:
   if i not in lookup:lookup[i]=len(Y);Y.append([[j,w]for j,w in enumerate(allY[i])if w])
   ys.append(lookup[i])
  claim[str(ii)]=[ys,tails]
 return {'prices':Y,'templates':claim}
def check(ty,dr,doc):
 r=Path(dr);Y=np.zeros((len(doc['prices']),142),dtype=np.int64)
 for j,p in enumerate(doc['prices']):
  for i,w in p:assert w>0 and Y[j,i]==0;Y[j,i]=w
 for tt,(yids,trees)in doc['templates'].items():
  t=int(tt);F,cnt,ids,R,D,ss,X,pr=loadpair(ty,r,t);cu=np.repeat(np.arange(len(F)),cnt);G=np.searchsorted(F,R['base']);n=max(max(i for i,v in q)for q in pr)+1;allow=np.zeros((n,len(F)),dtype=bool);allow[ss,G]=True;openq=[]
  for i,q in enumerate(pr):
   a,m=map(np.array,zip(*q))
   if hall(a,m,allow,cnt):openq.append(i)
  n0=len(openq)
  for yi in yids:
   y=Y[yi];val=X@y;mx=np.full((n,len(F)),-100000000,dtype=np.int64);np.maximum.at(mx,(ss,G),val);rhs=int(y@D);keep=[]
   for k in openq:
    aa,ww=map(np.array,zip(*pr[k]));b=mx[aa];ub=min(int(ww@b.max(axis=1)),int(cnt@b.max(axis=0)))
    if ub>=rhs:ub=maxpaid(mx[np.repeat(aa,ww)][:,cu])
    if ub>=rhs:keep.append(k)
   openq=keep
  assert set(openq)==set(map(int,trees)),(t,len(openq),len(trees))
  nt=0
  for i in openq:
   a,q=map(np.array,zip(*pr[i]));Z=(ss[:,None]==a[None,:]).astype(np.int8);ok=Z.sum(axis=1)>0;v=np.c_[X,Z,-Z];M={str(int(h)):v[(R['base']==h)&ok]for h in F};J=dict(options=M,target=np.r_[D,q,-q].tolist(),profiles=[([],list(zip(F.tolist(),cnt.tolist())))],layers=[]);nt+=test(J,0,trees[str(i)])
  print('PASS exact Hall / dual-certified bipartite role pricing / native integer leaves',ty,t,6414,'->',n0,'->',len(openq),'->0, strict integer leaf nodes',nt,flush=True)
if __name__=='__main__':
 ty,r=sys.argv[1:3];doc=make(ty,r);check(ty,r,doc);pth=Path(__file__).resolve().parent/f'certificate_examples/seven19_survivor_{ty}_T13_tail.json';pth.write_text(json.dumps(doc,separators=(',',':')));print('verified terminal templates',len(doc['templates']),flush=True)
