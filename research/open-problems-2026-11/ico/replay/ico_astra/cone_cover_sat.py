from pathlib import Path
from itertools import combinations
from refined_cnf import load,here,O,mul,sub,sign
from sys import argv
import json,numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import csc_array
def prepare(n,sz=1,mip=False):
 S=load(False);S=list(zip(*S))if n==32 else S
 def flag(tag):return next((a.split('=',1)[1]for a in argv if a.startswith(tag+'=')),None)
 suffix=flag('source')or f'full_vertex_cones{n}_{sz}'
 if n==32 and suffix=='full_vertex_cones32_2':suffix='full_vertex_cones32_4'
 prefix=flag('out')or f'/tmp/ico_conecover{n}_{sz}'
 drop=set(map(int,flag('drop').split(',')))if flag('drop')else set()
 X=json.loads((here/(suffix+'.json')).read_text());R=X['positive'];e=[(i,j) for i,w in enumerate(S)for j,v in enumerate(w)if v!=O];J=[]
 for i,j in e:J.append([k for k,(r,c)in enumerate(R)if r>>i&c>>j&1])
 print('n',n,'rectangles',len(R),'cell occupancy degrees',min(map(len,J)),max(map(len,J)),flush=True)
 if mip:
  A=np.array([[int(k in s)for k in range(len(R))]for s in map(set,J)]+[[int(c>>j&1)for r,c in R]for j in range(n)]);b=np.r_[np.ones(len(e)),np.ones(n)*sz];d=milp(np.ones(len(R)),integrality=np.ones(len(R)),bounds=Bounds(0,max(1,sz)),constraints=LinearConstraint(csc_array(A),b,np.inf),options={'time_limit':120,'mip_rel_gap':0});print('MIP scout',n,sz,d.status,d.fun,d.mip_dual_bound,flush=True);return
 # Allocate multiplicity bits x[r,j] as unary threshold; maximum useful multiplicity is sz, since a duplicate never contributes additional distinct covered rows.
 N=0;F=[]
 def new():
  nonlocal N
  N+=1;return N
 bits=[[new()for j in range(sz)]for r in R]
 for row in bits:
  for j in range(1,sz):F.append([-row[j],row[j-1]])
 for s in J:F.append([bits[q][0]for q in s])
 def count(xx,cap,need=None):
  lev=[[]]
  for k,x in enumerate(xx):
   o=lev[-1];a=[new()for _ in range(min(cap+1,k+1))];lev.append(a)
   for h,y in enumerate(a):
    # y iff at least h+1 among prefix: previous[h] OR (x AND previous[h-1]); previous[-1]=true.
    prev=o[h]if h<len(o)else 0;pre=o[h-1]if h>=1 else None
    if prev:F.append([-prev,y])
    F.append(([-x]if pre is None else[-x,-pre])+[y])
    F.append([-y]+([prev]if prev else[])+[x])
    if pre is not None:F.append([-y]+([prev]if prev else[])+[pre])
  if need==-1:return lev[-1][-1]
  if need is None:
   if cap+1<=len(lev[-1]):F.append([-lev[-1][cap]])
  else:F.append([lev[-1][need-1]])
 count([x for q in bits for x in q],11)
 if sz>1 and "deg1" not in argv:
  for j in range(n):
   if j not in drop:count([x for (r,c),q in zip(R,bits)if c>>j&1 for x in q],sz-1,sz)
 if 'refined'in argv:
  d=[count([x for k in s for x in bits[k][:2]],1,-1)for s in J]
  with open(prefix+'.meta','w')as ff:
   print(len(R),sz,len(e),file=ff)
   for t,(i,j)in enumerate(e):
    z=[u for u,(a,b)in enumerate(e[:t])if i!=a and j!=b and S[i][b]!=O and S[a][j]!=O and sign(sub(mul(S[i][j],S[a][b]),mul(S[i][b],S[a][j])))>0]
    print(d[t],len(J[t]),*J[t],len(z),*z,file=ff)
 f=Path(prefix+'.cnf');f.write_text('p cnf '+str(N)+' '+str(len(F))+'\n'+''.join(' '.join(map(str,r))+' 0\n'for r in F));print('n',n,'size',sz,'vars',N,'clauses',len(F),flush=True)
if __name__=='__main__':prepare(int(argv[1]),int(argv[2]),'mip'in argv)
