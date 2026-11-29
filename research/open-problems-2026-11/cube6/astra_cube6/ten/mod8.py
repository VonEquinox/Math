import numpy as np,sys,itertools
from collections import Counter
from pathlib import Path
p=Path(__file__).resolve().parent;H=np.fromfile(p.parent/'small/nonedge.bin','<u8');V=[v for v in range(1,128)if v.bit_count()<=3];F=[v for v in range(1,128)if v.bit_count()==4];T=[127^v for v in F];E=[v for v in V if v.bit_count()==2];mk=np.array([sum(1<<i for i,v in enumerate(V)if (v&m).bit_count()%2)for m in F+E],np.uint64);N=1500;stats=Counter()
cache={}
for z,l in enumerate(open(sys.argv[1])):
 if z>=N:break
 u=list(map(int,l.split()));q,e,zz=u[:3];lo=tuple(u[3:3+q]);s6=np.array(u[-7:][::-1]);# 126,125... mapping numeric ascending means omitted bits descending
 vv=np.ones(56,int)*10
 for j in lo:
  if j not in cache:cache[j]=int(H[j]).bit_count()-2*np.bitwise_count(H[j]&mk).astype(int)
  vv+=cache[j]
 ub=vv[:35].sum()+24*(2*zz-(25-int(sys.argv[2])-q));h6=sum(s6);abc=next((a,b,e-a-b) for a in range(e+1)for b in range(e-a+1)if -5*a-5*b+3*(e-a-b)==ub and -5*a+3*b-(e-a-b)==h6);a,b,c=abc;h=b-a-c;kk=(s6-h)//2
 r=[(vv[k]+2*h-sum(s6[i]for i in range(7)if t>>i&1))//4 for k,t in enumerate(T)];ok=all((vv[35+k]-e+2*sum(kk[i]for i in range(7)if x>>i&1)-4*sum(r0 for r0,t in zip(r,T)if t&x==x))%8==0 for k,x in enumerate(E));stats[ok]+=1
print(stats)
