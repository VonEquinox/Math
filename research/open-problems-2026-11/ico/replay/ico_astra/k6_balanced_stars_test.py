from original_eleven_cone_game import *
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
import numpy as np
G=json.load(open(D.parent/'ten_nine/k6Native.json'))['edge'];u=0
J=[i for i,e in enumerate(G)if u in e];assert len(J)==10
H=[A[j]for j in J];z=subprocess.run(['/tmp/ico_gam_dd_rank'],input=str(len(H))+' '+' '.join(str(v)for r in H for v in r)+'\n',text=True,capture_output=True,check=True);nr,p,t,*L=map(int,z.stdout.split());print('physical star 0 inactive gamma rays',nr,flush=True);assert nr==len(set(L))
S=[sum(1<<i for i,r in enumerate(L)if r>>j&1)for j in range(32)];Q={2**nr-1};ell=[sum(1<<i for i,r in enumerate(L)if not r&b)for b in B]
for xx in ell:Q|={z&xx for z in Q}
Y=set()
for tt in Q-{0}:
 row=sum(1<<k for k,s in enumerate(S)if tt&s);col=sum(1<<j for j,r in enumerate(B)if not r&row)
 if col:Y.add((row,col))
rr=[];cc=[]
for k,(s,e) in enumerate(Y):
 for t,(i,j)in enumerate(E):
  if s>>i&1 and e>>j&1:rr.append(k);cc.append(t)
mat=csr_matrix((np.ones(len(rr)),(rr,cc)),shape=(len(Y),len(E)));res=linprog(-np.ones(len(E)),A_ub=mat,b_ub=np.ones(len(Y)),bounds=(0,None),method='highs');print('native star balanced full true Gamma',nr,len(Y),'fractional binary charging candidate',-res.fun,flush=True)
