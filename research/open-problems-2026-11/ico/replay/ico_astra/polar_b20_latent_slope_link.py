"""Globally shared stationary-vs-moving flags. For EVERY true nonnegative separating facet row f, f(p)>0 iff f(X)>0 for X=p; otherwise iff f(y)>0 or f(X)>0, since p is strictly inside [y,X]. If X=p, its source representation may simultaneously be chosen for the measured matrix column. No identity of factor representations is required in the strict-interior branch."""
from polar_b20_each_latent_separator import *
from polar_b20_separator_cnf import use
from polar_cutgraph_budget import inf
def linked(k,r,secs,orient=0,full=0,rep=False):
 from polar_b20_true_moving_endpoints import payload
 V,E,_,_=inf(k);a,X=payload(k,r);kept=[i for i in range(len(V))if not r>>i&1];oldids={v:j for j,v in enumerate(kept)};J=[j for j,e in enumerate(E)if any(r>>b&1 for b in e)];tri=[]
 for jj,j in enumerate(J):
  y=next(b for b in E[j]if not r>>b&1);tri.append((a+jj,20+jj,oldids[y],X[jj][0],X[jj][1]));assert X[jj]==(20+jj,a+jj)
 s=inspect.getsource(use).replace('polar_b20_sep_{k}_{r}.json','polar_b20_eachsep_{k}_{r}.json').replace('polar_b20_sep_cnf_{k}_{r}_{orient}_{full}','polar_b20_linked_cnf_{k}_{r}_{orient}_{full}');assert "path.exists()else research(k,r)"in s;s=s.replace('else research(k,r)','else (_ for _ in ()).throw(ArithmeticError("need each-latent genuine separating menus"))')
 t=s.index('  choices=[]');s=s[:t]+'''  for ix,ip,iy,bx,bp in TRI:
   mov=V('strictly_moved',ix);xp,pp,yp=marks[ix],marks[ip],marks[iy]
   add(mov,-xp,pp);add(mov,-pp,xp)
   add(-mov,-pp,xp,yp);add(-mov,-xp,pp);add(-mov,-yp,pp)
   for l in lab:
    add(mov,-V('b',bx,l),V('b',bp,l));add(mov,-V('b',bp,l),V('b',bx,l))
'''+s[t:];s=s.replace('SMAP=seps,SCOL=cols','SMAP=seps,SCOL=cols,TRI=tri0');aux={};exec(s,dict(use.__globals__,tri0=tri),aux);aux['use'](k,r,secs,orient,full,rep)
if __name__=='__main__':linked(*map(int,sys.argv[1:6]),'--replay'in sys.argv)
