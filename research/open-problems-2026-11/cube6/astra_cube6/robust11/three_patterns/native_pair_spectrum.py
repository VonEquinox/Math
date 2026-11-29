"""Look only for affirmative covers, and accept no number absent exact verification at all native points."""
from pathlib import Path
from itertools import permutations,combinations_with_replacement
from collections import Counter
import numpy as np,json,sys
from scipy.optimize import milp,LinearConstraint,Bounds
p=Path(__file__).resolve().parent;out=p/'positive_spectrum';out.mkdir(exist_ok=True)
cs=[tuple(1-z.count(i)for i in range(7))for z in combinations_with_replacement(range(7),5)];I={c:i for i,c in enumerate(cs)};V=[s for s in range(1,64)if s!=3];hit=lambda s,c:sum(c[j]for j in range(6)if s>>j&1)==1
M=np.array([[int(hit(s,c))for c in cs]for s in range(64)]);G={}
def gen(gs):
 S={tuple(range(7))};O=set()
 while O!=S:O=set(S);S.update(tuple(v[i]for i in g)for v in O for g in gs)
 return sorted(S)
def cy(*x):
 t=list(range(7))
 for i,j in zip(x,x[1:]+x[:1]):t[i]=j
 return tuple(t)
def mu(g,h):return tuple(g[i]for i in h)
a=cy(0,1);b=cy(2,3);c=cy(2,3,4,5,6);d=mu(cy(3,6),cy(4,5));e=cy(2,3,4,5);f=cy(2,3,4);g=mu(cy(4,5),cy(2,3))
for name,gs in [('AS5',(a,b,c)),('S5',(b,c)),('AD5',(a,c,d)),('D5',(c,d)),('AC5',(a,c)),('C5',(c,)),('AS4',(a,b,e)),('S4',(b,e)),('AC4',(a,e)),('C4',(e,)),('A3S3',(a,b,f,cy(5,6))),('S2S3',(b,f,cy(5,6))),('A3C3',(a,f,cy(5,6))),('AS3',(a,b,f)),('E',(f,mu(a,cy(5,6)))),('A2B2C2',(a,b,cy(4,5))),('S3',(b,f))]:
 H=gen(gs);seen=set();R=[]
 for i,c0 in enumerate(cs):
  if i in seen:continue
  orb=sorted({I[tuple(c0[j]for j in h)]for h in H});seen.update(orb);R.append(orb)
 N=np.array([M[:,o].sum(axis=1)for o in R]).T;sz=np.array(list(map(len,R)));Q=np.unique(N[V],axis=0);G[name]=(R,np.vstack([Q,sz]),sz,len(H))
def go(k,r,names,cap):
 path=out/f'k{k}-m{r}.json'
 if path.exists():return True
 for nm in names:
  O,T,sz,order=G[nm];n=len(O);lo=np.r_[[k]*(len(T)-1),r];up=np.full(len(T),r);f=milp(np.zeros(n),bounds=Bounds(np.zeros(n),r//sz),integrality=np.ones(n),constraints=LinearConstraint(T,lo,up),options={'time_limit':cap})
  if f.x is None:continue
  X=np.rint(f.x).astype(np.int64);rr=[cs[i]for t,j in zip(X,O)for _ in range(t)for i in j];Y=[sum(hit(s,c)for c in rr)for s in range(64)];assert np.all(X>=0) and len(rr)==r and Y[0]==0 and min(Y[s]for s in V)>=k
  path.write_text(json.dumps(dict(k=k,m=r,group=nm,actual_h=Y[3],rows=rr,hits=Y),separators=(',',':')));print('NATIVE',k,r,nm,order,Y[3],flush=True);return True
 return False
if __name__=='__main__':
 which=int(sys.argv[1]);ofs=int(sys.argv[2]);run=int(sys.argv[3]);names=list(G)
 if run==0:names=names[:3]
 if run==1:names=names[3:10]
 if run==2:names=names[10:]
 if run==3:names=names[:]
 if run==4:names=names[:10]
 cap=.35 if run<3 else 1.0
 for j in range(1+which,61,3):
  k=j+ofs;R=(29*k+11)//12;d=60*R-145*k
  if d<=5 or k==11:continue
  go(k,R,names,cap)
