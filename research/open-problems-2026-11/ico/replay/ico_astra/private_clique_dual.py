"""Pricing: cover each target twice counting each rectangle occurrence once and each private occurrence once.
Private subset inside a single label must be pairwise rank-one compatible; price its per-rectangle weight by MW clique.
"""
from aggregate_orbits import *
from pathlib import Path
import subprocess,sys

def prep(path):
 S=load(False);P=[(i,j) for i,r in enumerate(S) for j,v in enumerate(r) if v!=O];X={p:k for k,(_,_,A) in enumerate(orbs) for p in A};D=np.load(RFILE);rr=D['reps'];
 with open(path,'w') as f:
  f.write(f'{len(P)} {len(rr)}\n');
  for i,j in P:
   q=''.join('1' if (i,j)!=(a,b) and sign(sub(mul(S[i][j],S[a][b]),mul(S[i][b],S[a][j])))<=0 else '0' for a,b in P);f.write(f'{i} {j} {X[i,j]} {q}\n')
  for a,b,size in rr:f.write(f'{a} {b}\n')

def run(maxit=40):
 D=np.load(RFILE);d=D['sizes'];c=D['counts'];rows=set(map(tuple,c.tolist()));path='/tmp/ico_prices.txt';prog='/tmp/ico_price';prep(path);subprocess.run(['g++','-O3','-std=c++17',str(here/'clique_price.cpp'),'-o',prog],check=True)
 for it in range(maxit):
  cc=np.asarray(list(rows));ans=linprog(-2*d,A_ub=cc,b_ub=np.ones(len(cc)),bounds=(0,None),method='highs');assert ans.success;w=np.rint(ans.x*1_000_000).astype('int64');
  if it==0 or it%1==0:print('it',it,'constraints',len(rows),'dual upper',-ans.fun,'w',w,flush=True)
  if -ans.fun <11-1e-7:print('Weighted private-clique relaxation cannot certify 12 even before full separation.',flush=True);break
  res=subprocess.run([prog,path],input='1000010 1 '+' '.join(map(str,w))+'\n',text=True,capture_output=True,check=True);print(res.stderr.strip(),flush=True);np1=0
  for line in res.stdout.splitlines():
   z=tuple(map(int,line.split()));
   if z not in rows:rows.add(z);np1+=1
  if np1==0:print('EXACT pricing: potential 12 if 2<d,w> > 11×1000010',2*d@w,flush=True);break
if __name__=='__main__':run()
