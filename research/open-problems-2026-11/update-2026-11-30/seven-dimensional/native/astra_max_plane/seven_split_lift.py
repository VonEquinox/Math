"""Search genuine 7D covers via splitting one augmented 6D coordinate; verify native output. No lower bound from failure."""
from itertools import combinations
from collections import Counter
from pathlib import Path
import numpy as np,json,warnings,sys,os
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore',message='Unrecognized options')
P=Path(__file__).parent;D=P.parent/'astra_cube6'/'small'
def load(p):
 J=json.loads(p.read_text()); C=Counter()
 if 'hyperplanes'in J:
  for r in J['hyperplanes']:
   assert r['b']==1
   v=tuple(r['a']);C[v+(2-sum(v),)]+=1
 else:C={tuple(1-int(x)for x in a):q for a,q in J.items()}
 assert all(sum(v)==2 for v in C);return C
def run(C,i,k,extra,sec):
 A=[];W=[];idx=[]
 for j,(a,m)in enumerate(C.items()):
  assert a[i] in a;x=a[:i]+a[i+1:];z=np.array([sum(v for l,v in enumerate(x)if s>>l&1)for s in range(64)],dtype=int)
  for b in sorted(set(1-z)):
   A.append((z+b==1).astype(int));W.append(x+(int(b),int(a[i]-b)));idx.append(j)
 G=np.vstack([np.array(idx)==j for j in range(len(C))]).astype(int);T=np.concatenate([np.array(A).T,G]);d=list(C.values())
 lo=[k-extra]*64+d;hi=[np.inf]*64+d;U=[d[j]for j in idx]
 r=milp(np.zeros(len(U)),integrality=np.ones(len(U)),bounds=Bounds(0,U),constraints=LinearConstraint(T,lo,hi),options=dict(time_limit=sec,threads=1,mip_rel_gap=1.))
 if r.x is None:return None
 u=np.rint(r.x).astype(int);Y=Counter({w:int(c)for w,c in zip(W,u)if c});Y[(0,)*6+(1,1)]+=extra
 h=[sum(t for a,t in Y.items()if sum(v for j,v in enumerate(a[:7])if s>>j&1)==1)for s in range(128)];assert h[0]==0 and min(h[1:])>=k and sum(Y.values())==sum(d)+extra
 return Y,Counter(h[1:])
def main(k,m,sec):
 for p in sorted(D.glob('upper-%d-*.json'%k),key=lambda p:int(p.name.split('-')[2])):
  C=load(p);z=sum(C.values());extra=m-z
  if extra<0:continue
  for i in range(7):
   r=run(C,i,k,extra,sec)
   if r:
    Y,h=r;out=dict(n=7,k=k,m=m,source=p.name,split=i,extra=extra,planes=[dict(den=1,normal=a[:7],mult=v)for a,v in Y.items()if v])
    path=P/'certificate_examples'/('small7_k%d_m%d_split.json'%(k,m));path.write_text(json.dumps(out,separators=(',',':'))+'\n');print('YES',k,m,p,i,extra,sorted(h.items()),flush=True);return
  print('no',k,m,p.name,extra,flush=True)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
