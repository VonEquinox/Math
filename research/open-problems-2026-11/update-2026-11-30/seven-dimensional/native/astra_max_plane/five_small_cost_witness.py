import sys,json
from pathlib import Path
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from five_cost_semigroup import solve
P=Path(__file__).parent
def native(js,k):
 X=np.array([[i>>j&1 for j in range(6)]for i in range(1,32)],dtype=int);a=np.zeros(31,dtype=int);h=c=0
 for v,d,m in js:
  assert v>0 and len(m)==6 and sum(m)==2*d and d>0;a+=v*(X@m==d);h+=3*v;c+=v*(m.count(0)==4 and m.count(d)==2)
 assert a.min()>=k;return h+c
def work(r,gap,path,A,C,H,D,w):
 if r==0:return
 I=np.flatnonzero(D==0);T=np.zeros(31,dtype=int);ex=[]
 for j in path:
  if j>0:T[j-1]+=1
  else:T-=A[-j-1];ex.append(-j-1)
 for q in range(int(sys.argv[1]),int(sys.argv[2])+1):
  k=10*q+r;fn=P/'certificate_examples'/f'five_paid_canonical_{k}.json'
  if fn.exists():break
  d=k+T
  if min(d)<0:continue
  z=milp(np.ones(len(I)),integrality=np.ones(len(I)),bounds=Bounds(0,k+5),constraints=LinearConstraint(A[I].T,d,d),options={'threads':1,'time_limit':float(sys.argv[3])});
  if z.x is None:continue
  u=np.rint(z.x).astype(int);assert np.all(u>=0)and all(u@A[I]==d);W=[(int(v),int(H[i][0]),list(map(int,H[i][1:])))for v,i in zip(u,I) if v]+[(1,int(H[i][0]),list(map(int,H[i][1:])))for i in ex];val=native(W,k);assert 10*val-78*k==gap;fn.write_text(json.dumps(W,separators=(',',':'))+'\n');print('native yes',k,val,flush=True);break
if __name__=='__main__':
 if len(sys.argv)==1:
  out=[];B=[0,9,16,24,32,40,48,56,63,71]
  for fn in sorted((P/'certificate_examples').glob('five_paid_canonical_*.json')):
   k=int(fn.stem.split('_')[-1]);u=native(json.loads(fn.read_text()),k);assert u==78*(k//10)+B[k%10];out.append((k,u))
  print(sorted(out))
 else:solve(work)
