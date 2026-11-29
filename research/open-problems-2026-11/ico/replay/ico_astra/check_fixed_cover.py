from refined_cnf import *
from residual_screen import div,add,sign,sub,mul
from construct_ico import fl,U
from collections import defaultdict
from itertools import product
import numpy as np,sys

def model(S,k,path):
 q=Path(path).read_text();listed={int(v) for z in q.splitlines() if z.startswith('v ') for v in z[2:].split() if int(v)};n,m=len(S),len(S[0]);assert all(x in listed or -x in listed for x in range(1,(m+n)*k+1));return [(sum(1<<i for i in range(n) if 1+i*k+l in listed),sum(1<<j for j in range(m) if 1+(j+n)*k+l in listed)) for l in range(k)]

def audit(S,rr,verbose=True,selected=None,overflow_only=False):
 n,m=len(S),len(S[0]);M={(i,j):[k for k,(a,b) in enumerate(rr) if a>>i&1 and b>>j&1] for i in range(n) for j in range(m)};assert all(bool(z)==(S[i][j]!=O) for (i,j),z in M.items());F=[[] for _ in rr]
 for e,ls in M.items():
  if len(ls)==1:F[ls[0]].append(e)
 if selected is not None:F=selected
 mats=[];fixed=0;Ng=0;AUX=[]
 for k,P in enumerate(F):
  adj=defaultdict(list)
  for i,j in P:adj[i].append((n+j,S[i][j]));adj[n+j].append((i,S[i][j]))
  tab={};rows=sorted(adj)
  for u in rows:
   if u in tab:continue
   cc=Ng;Ng+=1;tab[u]=(cc,U);todo=[u]
   while todo:
    x=todo.pop();_,fx=tab[x]
    for v,w in adj[x]:
     vv=div(w,fx)
     if v in tab:
      if tab[v]!=(cc,vv):return ('private-cycle',{'k':k,'edge':[x,v],'seen':str(tab[v]),'needed':str(vv)})
     else:tab[v]=(cc,vv);todo.append(v)
  mats.append(tab)
 ratios=[];constraints=[];eqs=[];bounds=[]
 for i in range(n):
  for j in range(m):
   if S[i][j]==O:continue
   constant=O;ts=[];known=0
   for l in M[i,j]:
    tab=mats[l]
    if i not in tab or n+j not in tab:continue
    known+=1;(a,xi),(b,xj)=tab[i],tab[n+j];v=mul(xi,xj)
    if a==b:constant=add(constant,v)
    else:ts.append((a,b,v))
   cap=sub(S[i][j],constant);sg=sign(cap)
   if sg<0 or (not sg and ts) or (not overflow_only and sg>0 and known==len(M[i,j]) and not ts):return('full-cell-over-or-underfill',{'ij':[i,j],'constant':str(constant),'S':str(S[i][j]),'forced-different':len(ts),'known':known,'all':len(M[i,j])})
   if not ts:continue
   for a,b,v in ts:ratios.append((a,b,div(cap,v),(i,j)))
   constraints.append((i,j,ts,cap));
   if known==len(M[i,j]):eqs.append(len(constraints)-1)
 d={(i,i):U for i in range(Ng)};src={}
 for a,b,v,cell in ratios:
  if (a,b) not in d or sign(sub(d[a,b],v))>0:d[a,b]=v;src[a,b]=[cell]
 for k in range(Ng):
  for i in range(Ng):
   if (i,k)not in d:continue
   for j in range(Ng):
    if(k,j)not in d:continue
    v=mul(d[i,k],d[k,j]);
    if (i,j)not in d or sign(sub(d[i,j],v))>0:d[i,j]=v;src[i,j]=src.get((i,k),[])+src.get((k,j),[])
    if i==j and sign(sub(v,U))<0:return ('gauge-product-cycle',{'cycle':src[i,i],'bound':str(v)})
 # Bounds from complete *pointwise* sum of all positive forced contributions, propagating lower ratios from reverse paths.
 for i,j,ts,c in constraints:
  lo=O
  for a,b,v in ts:
   if (b,a) in d:lo=add(lo,div(v,d[b,a]))
  if sign(sub(lo,c))>0:return ('joint-capacity',{'ij':[i,j],'forced-lower':str(lo),'available':str(c)})
 return ('open',{'gauges':Ng,'private-count':[len(x) for x in F],'cap-inequalities':len(constraints),'exact-fill':len(eqs)})
if __name__=='__main__':
 from axial_deleted import S0
 S=S0()
 for path in sys.argv[1:]:
  rr=model(S,9,path);print(path,rr,audit(S,rr),flush=True);(here/('coords_'+Path(path).stem+'.json')).write_text(json.dumps(rr)+'\n')
