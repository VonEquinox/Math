from aggregate_orbits import *
from functools import cmp_to_key
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
import subprocess

def prep():
 S=load(False);V=sorted({v for deg,v,orb in orbs},key=fl);Omap={p:i for i,(_,_,A) in enumerate(orbs) for p in A};num=[[V.index(orbs[Omap[i,j]][1]) if (i,j) in Omap else -1 for j in range(30)] for i in range(32)];rat=sorted({div(v,w) for v in V for w in V},key=cmp_to_key(lambda a,b:sign(sub(a,b))));file='/tmp/ico_actual_submat_input';rr=np.load(RFILE)['reps'];
 with open(file,'w') as f:
  f.write(f'32 30 {len(rr)} {len(V)}\n');f.write(' '.join(f'{Omap.get((i,j),-1)} {num[i][j]}' for i in range(32) for j in range(30))+'\n');f.write(' '.join(str(rat.index(div(a,b))) for a in V for b in V)+'\n');f.write(' '.join(str(fl(a)) for a in V)+f'\n{V.index((1,0))}\n');f.write('\n'.join(f'{a} {b}' for a,b,n in rr)+'\n')
 cmd='/tmp/ico_truecontact';subprocess.run(['g++','-O3','-std=c++17',str(here/'actual_contacts.cpp'),'-o',cmd],check=True);return cmd,file

def run():
 cmd,path=prep();d=np.load(RFILE)['sizes'];fp='/tmp/ico_truecontact.txt';
 with open(fp,'w') as f:subprocess.run([cmd,path,'with_mass'],stdout=f,check=True)
 a=np.loadtxt(fp);print('exactly feasible contact profiles by construction',len(a),flush=True);mat=np.unique(a[:,:10].astype('int64'),axis=0);print('unique integer constrained profiles',len(mat),flush=True);sol=linprog(-2*d,A_ub=mat,b_ub=np.ones(len(mat)),bounds=(0,None),method='highs');print('invariant two-cover/saturation dual bounded by',sol.fun,'weights',sol.x,flush=True)
 # Mix per-component contact plus exact normalized numerical mass; unrestricted coefficient for exact equations
 mat=np.hstack([a[:,:10],a[:,10:]]);tar=np.r_[2*d,d];res=linprog(-tar,A_ub=mat,b_ub=np.ones(len(mat)),bounds=[(0,None)]*10+[(None,None)]*10,method='highs');print('mass+contact partial feasible set dual (upper bound, not certificate)',res.status,res.fun,res.x,flush=True)
if __name__=='__main__':run()
