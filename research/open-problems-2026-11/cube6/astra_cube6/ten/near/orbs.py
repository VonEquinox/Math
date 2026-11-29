from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
import numpy as np,sys
G=int(sys.argv[1]);H=np.fromfile('nonedge.bin','<u8');I=np.arange(len(H));ivs={int(v):i for i,v in enumerate(H)};L=[i for i in range(1,128) if i.bit_count()<=3];li={i:k for k,i in enumerate(L)};E=list(combinations(range(7),2));A=list(map(int,list(open('six10.graphs'))[G].split()));assert A[0]==G;es={E[i] for i in range(21) if A[1]>>i&1};d=A[5:];gps=[];V=[]
for p in permutations(range(7)):
 if {tuple(sorted((p[i],p[j]))) for i,j in es}!=es:continue
 ips=[li[sum(1<<p[j] for j in range(7) if v>>j&1)] for v in L];gps.append(p);V.append(ips)
lo=set(range(63));part=[]
while lo:
 j=min(lo);o=sorted({p[j] for p in V});part.append(o);lo-=set(o)
Y=[sum(1<<j for j in o) for o in part];need=[sum(d[j] for j in o) for o in part];wt=lambda m:sum((10,2,1)[v.bit_count()-1] for j,v in enumerate(L) if m>>j&1);raw={int(i) for i in np.load('six10-col1/g%d.npy'%G) if wt(int(H[i])) in (45,46,48,60)};seen=set();orbs=[]
for j in sorted(raw):
 if j in seen:continue
 h=int(H[j]);s=[i for i in range(63) if h>>i&1];orb={ivs[sum(1<<p[i] for i in s)] for p in V};seen|=orb
 if not orb<=raw:continue
 c=[(h&y).bit_count() for y in Y];orbs.append((wt(h),c,sorted(orb)))
N=Path(sys.argv[2]);f=N.open('w');print(G,25-len(es),len(part),len(orbs),file=f);print(*need,file=f);print(*Y,file=f)
for w,ct,o in orbs:print(w,len(o),*ct,*o,file=f)
f.close();print('graph',G,'edges',len(es),'group',len(gps),'vertex orbit sizes',list(map(len,part)),'demand',need,'retained primitive supports',sum(len(x) for _,_,x in orbs),'transitive column orbits',len(orbs),'units',sum(w==60 for w,_,_ in orbs),'nonunits >=32',sum(32<=w<60 for w,_,_ in orbs),flush=True)
