"""Grounded rank<=4 on one full-matrix midpoint shore: choose an actual spanning four-axis set, then require each other axis to have a circuit involving it."""
from global_radon import *
from even_common_exception import all_masks
import hashlib,subprocess as sp,sys
def build(out,side=0,rep='all',w=11,base=None,T=None,br=None):
 if T is None or not base:
  base='/tmp/ico_bbase_'+str(side)+'.cnf';T,_,br=run(base,0,'union','sparse',w)
 pairs=[road,vc][side];m=len(pairs);reps=all_masks(pairs,side);Bs=sorted({u for u,v in enumerate(reps)if u==v and u.bit_count()==4});bx=Bs if rep=='all'else [Bs[int(rep)]];f=open(base,'rb');h=f.readline().split();nn,n=map(int,h[2:]);extra=[];cache={}
 def new():
  nonlocal nn;nn+=1;return nn
 def add(*v):extra.append(v)
 def un(mk,l):
  k=mk,l
  if k in cache:return cache[k]
  if mk&(mk-1):v=new();x=[T[side][i][l]for i in range(m)if mk>>i&1];add(-v,*x);[add(-z,v)for z in x];cache[k]=v
  else:cache[k]=T[side][mk.bit_length()-1][l]
  return cache[k]
 add(br if side==0 else -br);selectors=[]
 for B in bx:
  sig=new();selectors.append(sig)
  # Every useful factor coordinate must be present at some spanning midpoint; this also covers degenerate ranks <4 by padding.
  for l in range(w):add(-sig,un(B,l))
  for i in range(m):
   if B>>i&1:continue
   opts=[];q=B
   while q:
    # Positive coefficient for row i; nonempty right-hand side q, arbitrary disjoint left-basis term p. 
    # Positivity of true rows forces actual support equivalence: T_i OR union(p) = union(q).
    rem=B^q;p=rem
    while True:
     y=new();opts.append(y)
     for l in range(w):
      rhs=un(q,l);a=T[side][i][l]
      add(-y,-a,rhs)
      if p:
       b=un(p,l);add(-y,-b,rhs);add(-y,-rhs,a,b)
      else:add(-y,-rhs,a)
     if not p:break
     p=(p-1)&rem
    q=(q-1)&B
   add(-sig,*opts)
 add(*selectors)
 with open(out,'wb')as dest:dest.write(f'p cnf {nn} {n+len(extra)}\n'.encode());shutil.copyfileobj(f,dest);dest.writelines((' '.join(map(str,z))+' 0\n').encode()for z in extra)
 f.close();print('shore',side,'basis reps',len(Bs),'selected',len(bx),'variable/clauses',nn,n+len(extra),'basis return',bx[:4],flush=True);return T
import shutil
if __name__=='__main__':build(sys.argv[1],int(sys.argv[2]),sys.argv[3]if len(sys.argv)>3 else'all')
