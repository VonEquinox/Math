"""Exact finite multicover + projection charge and canonical symmetry. Finite yes answers also verified on all 127 geometric points."""
from pathlib import Path
from itertools import combinations,permutations
from functools import cache
from math import gcd
from collections import Counter
import numpy as np,sys,json,subprocess,tempfile,os
P=Path(__file__).parent;E=list(combinations(range(8),2));Q={tuple(int(j)for j in x.split()[:8]):int(x.split()[-1])for x in Path(os.environ.get('SEVEN_CHARGE_PATH','/tmp/s7charge.txt')).read_text().splitlines()}
def charges(v,ed):
 d,*u=v;out=[]
 for i,j in ed:
  a=(d,)+tuple(sorted([u[i]+u[j]]+[x for s,x in enumerate(u)if s not in(i,j)]));z=gcd(*a);out.append(Q[tuple(x//z for x in a)])
 return out
class SAT:
 def __init__(self):self.n=0;self.cc=[]
 def var(self):self.n+=1;return self.n
 def cl(self,*t):self.cc.append(t)
 def thresh(self,l,n):
  if len(l)<=1:return l
  h=len(l)//2;A=self.thresh(l[:h],n);B=self.thresh(l[h:],n);V=tuple(self.var()for i in range(min(len(A)+len(B),n)))
  for i in range(len(A)+1):
   for j in range(len(B)+1):
    k=i+j
    if 0<k<=len(V):self.cl(*((-A[i-1],)if i else ()),*((-B[j-1],)if j else ()),V[k-1])
    if k<len(V):self.cl(*((A[i],)if i<len(A)else ()),*((B[j],)if j<len(B)else ()), -V[k]);
  return V
 def bounds(self,L,lo,hi):
  L=tuple(L)
  if hi<lo or len(L)<lo:self.cl();return
  if lo==len(L):
   for v in L:self.cl(v)
   return
  if hi==0:
   for v in L:self.cl(-v)
   return
  if not lo and hi>=len(L):return
  h=min(len(L),hi+1 if hi<len(L)else lo);v=self.thresh(L,h)
  if lo:self.cl(v[lo-1]);
  if hi<len(L):self.cl(-v[hi]);
 def dump(self,path):
  with open(path,'w')as f:
   print('p cnf',self.n,len(self.cc),file=f)
   for x in self.cc:print(*x,0,file=f)
def run(f,seconds,outdir):
 g=int(Path(f).stem[1:]);J=np.load(f);t=int(J['remainder']);d=J['req'];k=7;m=19;C=[tuple(map(int,v))for v in J['v']];A=np.unpackbits(J['bits'],axis=1,bitorder='little')[:,1:].astype(int);w=J['weights'].astype(int);U=np.min(t-np.where(A==0,d,0),axis=1);caps=Counter();bits=[];budget=[]
 edge=[e for i,e in enumerate(E)if g>>i&1];Q0=np.array([charges(v,edge)for v in C]);U[np.max(Q0,axis=1)==2]=0
 vals=A@w.T;maxm=vals.max(axis=0);slack=t*maxm-(w@d);diff=maxm[None,:]-vals;assert min(slack)>=0
 for i,u in enumerate(U):
  U[i]=min([u]+[int(s//a)for s,a in zip(slack,diff[i])if a>0]);
 graph=frozenset(edge);G=[p for p in permutations(range(8))if frozenset(tuple(sorted((p[a],p[b])))for a,b in graph)==graph];Id={v:i for i,v in enumerate(C)};assert len(Id)==len(C)
 imgs=[]
 for p in G:imgs.append([Id.get((v[0],)+tuple(v[j+1]for j in p),-1)for v in C]);
 UU=U.copy();
 for im in imgs:UU=np.minimum(UU,[U[i]if i>=0 else 0 for i in im]);
 U=UU;I=sorted(np.flatnonzero(U>0),key=lambda i:(-Q0[i].sum(),-A[i]@d,int(i)));S=SAT();vs={i:[S.var()for _ in range(U[i])]for i in I}
 for x in vs.values():
  for a,b in zip(x,x[1:]):S.cl(-b,a)
 for im in imgs:
  eq=None
  for i in I:
   j=im[i];assert j in vs and len(vs[j])==len(vs[i]);
   if i==j:continue
   for a,b in zip(vs[i],vs[j]):
    e=()if eq is None else(-eq,);S.cl(*e,a,-b);z=S.var();S.cl(*e,a,b,z);S.cl(*e,-a,-b,z);eq=z
 aref=lambda zz:[a for j in zz for a in vs[j]]
 S.bounds(aref(I),t,t)
 for h,r in enumerate(d):
  hi=min([t]+[int(r)+int(slack[j]//w[j,h]) for j in range(len(w))if w[j,h]>0]);
  if r or hi<t:S.bounds(aref(i for i in I if A[i,h]),int(r),hi)
 for h,e in enumerate(edge):S.bounds(aref(i for i in I if Q0[i,h]==1),0,2)
 seen=set()
 for c,s in enumerate(slack):
  for r in range(1,t):
   zz=tuple(i for i in I if diff[i,c]*(r+1)>s);key=(r,zz)
   if key not in seen:S.bounds(aref(zz),0,r);seen.add(key)
 outdir.mkdir(exist_ok=True,parents=True);fn=outdir/f'g{g}.cnf';S.dump(fn);print('cnf',g,len(C),'symkeep',len(I),'vars',S.n,'clauses',len(S.cc),flush=True)
 z=subprocess.run([str(P.parent/'ico_mining/external/Cadical/build/cadical'),'-t',str(seconds),'-q',str(fn)],capture_output=True,text=True);st=z.returncode;print('status',g,st,z.stdout.splitlines()[:1],flush=True)
 if st==10:
  ones={int(v)for l in z.stdout.splitlines()if l.startswith('v ')for v in l[2:].split()if int(v)>0};x=[sum(v in ones for v in vs[i])for i in I];assert sum(x)==t and min(A[I].T@x-d)>=0;src=[dict(den=1,normal=[int(j in e)for j in range(7)],mult=1)for e in edge]+[dict(den=C[i][0],normal=C[i][1:8],mult=r)for i,r in zip(I,x)if r];h=[sum(y['mult']for y in src if sum(a for j,a in enumerate(y['normal'])if p>>j&1)==y['den'])for p in range(128)];assert min(h[1:])>=7 and h[0]==0;J0=dict(n=7,k=7,m=19,g=g,planes=src);(P/'certificate_examples'/'small7_k7_m19_cadical.json').write_text(json.dumps(J0,separators=(',',':'))+'\n');print('YES',Counter(h[1:]),flush=True)
 return st
if __name__=='__main__':
 for g in sys.argv[3:]:
  if run(g,int(sys.argv[1]),Path(sys.argv[2]))==10:break
