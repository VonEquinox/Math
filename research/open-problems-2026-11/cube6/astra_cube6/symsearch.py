from core import *
import argparse, json, time, sys
from pathlib import Path
from itertools import chain
from scipy.optimize import linprog
from scipy.sparse import vstack
z7=tuple(range(7));path=Path(__file__).parent
def tran(t,g):return tuple(sorted(g[i] for i in t))
def cyc(*cs):
 g=list(z7)
 for c in cs:
  for i,j in zip(c,c[1:]+c[:1]):g[i]=j
 return tuple(g)
def prod(g,h):return tuple(g[i] for i in h)
def inv(g):return tuple(g.index(i) for i in z7)
def conj(g,h):return prod(prod(h,g),inv(h))
def ordg(g):
 k=1;q=g
 while q!=z7:q=prod(g,q);k+=1
 return k
def orbits(T,d,gens):
 ix={t:i for i,t in enumerate(T)};deltas=[[ix[d(t,g)] for t in T] for g in gens]
 seen=set();L=[]
 for j in range(len(T)):
  if j in seen:continue
  seen.add(j);o=[j]
  for j0 in o:
   for delta in deltas:
    h=delta[j0]
    if h not in seen:seen.add(h);o.append(h)
  L.append(o)
 return L
def sysbuild(gens):
 os=orbits(S,tran,gens);oc=orbits(B,lambda t,g:tuple(t[i] for i in g),gens)
 At=np.stack([A[[x[0] for x in os]][:,c].sum(1) for c in oc],1)
 return At,os,oc
def opt(At,os,oc,k,p,lim):
 y=target(k,p);tar=y[[r[0] for r in os]]
 for r in os:assert all(y[r]==tar[os.index(r)])
 cost=np.array([len(c) for c in oc]);n=(49*k+19)//20
 mx=np.minimum(n//cost,np.min(np.floor_divide(tar[:,None],At,where=(At!=0),out=np.full_like(At,n)),axis=0))
 res=milp(np.zeros(len(oc)),bounds=Bounds(np.zeros(len(oc)),mx),integrality=np.ones(len(oc)), constraints=LinearConstraint(csc_matrix(At),tar,tar),options=dict(time_limit=lim,mip_rel_gap=0))
 if res.x is None:return res.status,None
 xx=np.zeros(len(B),int)
 for q,v in zip(oc,np.rint(res.x).astype(int)):xx[q]=v
 assert (A@xx==y).all() and xx.sum()==n
 return res.status,{''.join(str(i) for i in B[j]):int(c) for j,c in enumerate(xx) if c}
def stab(p):
 return [g for g in permutations(z7) if sorted(tran(S[s],g) for s in p)==sorted(S[s] for s in p)]
def reducegens(G):
 gen=[];group={z7}
 for g in G:
  if g in group:continue
  gen.append(g);group=set([z7]);q=[z7]
  for h in q:
   for t in gen:
    z=prod(t,h)
    if z not in group:group.add(z);q.append(z)
 return gen
def cgen(G):
 out=[];seen=set()
 for g in sorted(G,key=ordg,reverse=True):
  if g in seen or g==z7:continue
  seen.update(conj(g,h) for h in G);out.append(g)
 return out
def getG(G):
 v=cgen(G); yield 'full',reducegens(G)
 for g in v:yield str(g),[g]
if __name__=='__main__':
 pp=argparse.ArgumentParser();pp.add_argument('--lim',type=float,default=.8);pp.add_argument('--k',type=int,nargs='+',default=[11,31,51]);pp.add_argument('--lo',type=int,default=0);pp.add_argument('--hi',type=int,default=16);pp.add_argument('--max-orbits',type=int,default=140);pp.add_argument('--full-only',action='store_true');args=pp.parse_args()
 for a,(p,n) in enumerate(P):
  if not(args.lo<=a<=args.hi):continue
  G=stab(p);seen=set()
  for gn,gens in getG(G):
   if args.full_only and gn!='full':continue
   M,rows,cols=sysbuild(gens)
   key=tuple(tuple(sorted(c)) for c in cols)
   if len(cols)>args.max_orbits or key in seen:continue
   seen.add(key)
   for k in args.k:
    t0=time.monotonic();st,cert=opt(M,rows,cols,k,p,args.lim)
    print(a,len(G),gn,len(rows),len(cols),k,st,round(time.monotonic()-t0,2),flush=True)
    if cert:
      fn=path/('cert-%s-%s.json'%(k,a));fn.write_text(json.dumps(cert));print('FOUND',str(fn),cert,flush=True)
