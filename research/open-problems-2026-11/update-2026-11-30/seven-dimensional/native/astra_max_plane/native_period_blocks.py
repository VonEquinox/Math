"""Constructive local support Möbius trades on fixed symmetric coordinate blocks. Native normal has one negative; no full symmetry claim."""
from math import comb,lcm,prod
from fractions import Fraction as F
from functools import cache
import itertools,sys,numpy as np
from star_cover_witness import solve_mod
from scipy.optimize import milp,Bounds,LinearConstraint
import warnings
warnings.filterwarnings('ignore',message='Unrecognized options')
@cache
def tbl(u,b,tau,inside):
 def P(s):return F((-1)**tau*comb(s-1,tau)-1,s)
 d=u-b
 if inside:
  return int(d==0)+sum((-1)**h*comb(d,h)*P(b+h)for h in range(d+1))
 if not d:return 0
 return -sum((-1)**h*comb(d-1,h)*P(b+1+h)for h in range(d))
def go(blocks,sw,tm=20):
 n=sum(blocks); k=sum(F(1,i)for i in range(1,n+1)).denominator;D=lcm(*range(1,n+1))//k
 assert D==3
 allb=list(itertools.product(*(range(c+1)for c in blocks))); perms=[tuple(range(len(blocks)))];ind=[q for q,w in enumerate(blocks)if w==blocks[0]]
 if sw:perms=[tuple(list(z)+list(range(len(ind),len(blocks))))for z in itertools.permutations(ind)]
 def maps(a,g):
  return {(tuple(a[i]for i in p),p.index(g) if g is not None else None)for p in perms}
 B=[a for a in allb if sum(a)and(a,None)==min(maps(a,None))];w=[F(k,s*comb(n,s)) for s in map(sum,B)];den=D
 cols=[];Meta=[];L=[]
 for a in allb:
  u=sum(a)
  for g,c in enumerate(a):
   if not c:continue
   orb=maps(a,g)
   if (a,g)!=min(orb):continue
   for h in [3,4,5,6,7,8,9]:
    if h>=u:continue
    v=[]
    for b in B:
     z=0
     if sum(b)>=u-h and sum(b)<=u:
      p=tbl(u,sum(b),h,True);q=tbl(u,sum(b),h,False)
      for ap,gp in orb:
       if all(y>=x for x,y in zip(b,ap)):
        z+=prod(comb(c-x,y-x)for c,x,y in zip(blocks,b,ap))*(b[gp]*p+(ap[gp]-b[gp])*q)
     v.append(F(z))
    scale=lcm(*(z.denominator for z in v));f=scale//3 if scale%3==0 else scale
    if not any((3*t*f)%3 for t in v):continue
    cc=np.array([int(t*3*f) for t in v],dtype='int64');assert all(t*3*f==int(t*3*f)for t in v)
    cols.append(cc);nc=sum(prod(comb(c,i)for c,i in zip(blocks,ap))*ap[gp]for ap,gp in orb);L.append(f*nc);Meta.append((a,g,h,f))
 G=np.array(cols).T;Y=np.array([int(z*3)for z in w],dtype='int64');print(n,blocks,sw,'rows',len(B),'columns',len(cols),'k',k, 'min b',min(w),flush=True)
 try:x=solve_mod(G%3,Y%3,3,3);print('true mod3 lattice',int(min((Y-G@x)//3)),sum(L[i]*c for i,c in enumerate(x)), 'required',sum(k//i for i in range(1,n+1)),flush=True)
 except AssertionError:print('false mod3 lattice',flush=True);return
 import json
 from pathlib import Path
 J=Path(__file__).parent/'certificate_examples'
 np.savez_compressed('/tmp/maxplane_period'+str(n)+'_'+str(blocks)+str(sw)+'.npz',G=G,Y=Y,L=L)
 sol=milp(np.array(L,dtype=float).tolist()+[0]*len(B),integrality=np.ones(len(L)+len(B)),bounds=Bounds(0,np.inf),constraints=LinearConstraint(np.hstack([G,3*np.eye(len(B),dtype='int64')]),Y,Y),options={'time_limit':tm,'threads':1,'mip_rel_gap':1,'presolve':True})
 print('milp found',sol.x is not None,flush=True)
 if sol.x is not None:
  X=np.rint(sol.x).astype('int64');binx=X[len(L):];X=X[:len(L)];assert min(binx)>=0 and min(X)>=0 and np.array_equal(G@X+3*binx,Y)
  out=dict(n=n,k=k,blocks=blocks,swap=sw,binary=[[b,int(t)]for b,t in zip(B,binx)if t],star=[[a,g,h,int(t)*f]for(a,g,h,f),t in zip(Meta,X)if t]);(J/('native_first_blocks_n%d.json'%n)).write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':go(tuple(int(x)for x in sys.argv[1].split(',')),int(sys.argv[2]),int(sys.argv[3]))
