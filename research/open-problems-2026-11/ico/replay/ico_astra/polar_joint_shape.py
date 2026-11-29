"""Numerical scout for common factor shape over TARGET COLUMNS, not independent per-column allocations. Exact section/face geometry; random shape values are lower estimates for a single face charge and can falsify a proposed bound, never establish one."""
from polar_value_capacity import pre,S,G,here
from refined_cnf import O
from math import sqrt
import json,numpy as np,sys
PH=(1+sqrt(5))/2
def data(D):
 tag='_'.join(map(str,D))if D else'full';X=json.loads((here/f'polar_value_exact_{tag}.json').read_text());w=X['w'];ss,T,rs,vals=pre(D);Z=np.asarray([[float(a)+float(b)*PH for a,b in r]for r in vals]);Q=np.asarray([[float(a)+float(b)*PH for a,b in j]for j in S]);G0=[g for g in G if {g[j]for j in D}==set(D)];E={(i,j)for i in range(30)for j in range(32)if S[i][j]!=O};I={};nf=0
 while E:
  i,j=min(E);o={(g[32+i],g[j])for g in G0};assert o<=E;E-=o
  for e in o:I[e]=nf
  nf+=1
 out=[]
 for r,c,_ in T:
  src=[i for i,s in enumerate(rs)if not(s&~r)];rows=[i for i in range(30)if r>>i&1];js=[j for j in range(32)if c>>j&1];rays=Z[np.ix_(src,rows)];rays=rays/rays.sum(axis=1)[:,None];iq=1/Q[np.ix_(rows,js)].T;wg=np.asarray([[w[I[i,j]]for i in rows]for j in js]);out.append((r,c,src,rows,js,rays,iq,wg))
 return X,out,I,rs,vals
def go(D):
 X,T,I,rs,vals=data(D);maxv=0;bad=0;allv=[];g=np.random.default_rng(20261128)
 for r,c,idx,rows,J,R,h,w in T:
  if len(R)==1:V=R
  else:
   use=[R]
   for a in [0.04,0.2,1.,4.]:
    co=g.dirichlet(np.ones(len(R))*a,size=24);use.append(co@R)
   V=np.vstack(use)
  v=(V@((h*w).T))/np.max(V[:,None,:]*h[None,:,:],axis=2);cost=v.sum(axis=1);b=float(cost.max());maxv=max(maxv,b);bad+=int(11*b>X['demand']);allv.append((b,r,c,len(R),len(J)))
 print('fixed polar charged orbit',D,'sampled common-shape max (LOWER estimate)',maxv,'budget needed',X['demand']/11,'face orbit count already violating a direct >11 bound',bad,'largest',sorted(allv,reverse=True)[:7],flush=True)
if __name__=='__main__':go(list(map(int,sys.argv[1:])))
