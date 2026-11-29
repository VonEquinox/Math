"""Rank-two real oriented matroid shared across all mandatory extremal T columns of a putative balanced T=Q∩H^4 in dimension 6. Keep unmarked missing points arbitrary. Sparse true support variables are never column maximalized."""
from polar_b20_true_sparse_lift import data
from polar_b20_true_mother import intrinsic,h
import polar_b17_last_joint as HP
import refined_cnf as base
from itertools import combinations,permutations
import inspect,sys,subprocess
def mk(T,full=True,source=False):
 from polar_b20_true_sparse_lift import mk as oldmk
 src=inspect.getsource(oldmk);src=src.replace("def mk(T):","def parent(T):").split("def work(")[0]
 # Reuse the small pure sparse augmentation, not its solver. Capture the code string it returned.
 idx=src.index("aux={};exec(s,dict(");src=src[:idx]+"return s";aux={};exec(src,dict(globals()),aux);s=aux['parent'](T)
 pos=s.index(" print('vars clauses shape")
 addcode=""" # A projective slope strict weak order and a sign; corresponds to (eps,eps*t) in a chart whose finite coordinate avoids every nonzero slot.
 def lt(i,j):return V('pLT',i,j)
 def sg(i):return V('psign',i)
 def nz(i):return V('pnonzero',i)
 def mot(cb):return V('actualplanarmotif',*cb)
 for i,j in combinations(lab,2):add(-lt(i,j),-lt(j,i))
 for i,j,q in permutations(lab,3):
  add(-lt(i,j),-lt(j,q),lt(i,q));add(lt(i,j),lt(j,q),-lt(i,q))
 for s0 in range(1,4):
  for cb in combinations(lab,s0):
   v=mot(cb)
   for j in Ttrue:add(-V('truecircuit',j,*cb),v)
   if s0==1:
    add(-v,-nz(cb[0]));continue
   for i in cb:add(-v,nz(i))
   if s0==2:
    i,j=cb;add(-v,-lt(i,j));add(-v,-lt(j,i));add(-v,-sg(i),-sg(j));add(-v,sg(i),sg(j));continue
   for i,j in combinations(cb,2):add(-v,lt(i,j),lt(j,i))
   for i,j,q in permutations(cb):
    for a,b in ((i,j),(j,q)):
     add(-v,-lt(i,j),-lt(j,q),-sg(a),-sg(b));add(-v,-lt(i,j),-lt(j,q),sg(a),sg(b))
 # On every true support, each positively used source is in some elementary nonnegative dependence on the projected quotient. This holds even when a native physical column is not an extreme point of T.
 if FULL:
  for j in range(m):
   local={}
   for r0 in range(1,4):
    for cb in combinations(lab,r0):
     t=V('subcircuit',j,*cb);local[cb]=t;add(-t,mot(cb))
     for a in cb:add(-t,V('b',j,a))
   for a in lab:add(-V('b',j,a),*(t for cb,t in local.items()if a in cb))
"""
 s=s[:pos]+addcode+s[pos:];
 if source:return s
 aux={};exec(s,dict(vars(base),Ttrue=T,FULL=full,permutations=permutations),aux);return aux['encode']
def work(k,r,secs,rep=False):
 T,n=data(k,r);B=intrinsic(k,r);assert n==20;print('actual globally oriented rank2 planar circuits: definitely extreme across ALL possible true submasks',len(T),sorted(T),flush=True);HP.get=lambda _:B;HP.encode=mk(T);HP.run(1,secs,rep,k,r,f'polar_b20_planar_{k}_{r}')
if __name__=='__main__':work(*map(int,sys.argv[1:4]),'--replay'in sys.argv)
