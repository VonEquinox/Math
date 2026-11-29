"""Seven sixth coefficients and mod-8 even-degree shadows without searching any pair/triple error positions. Adapted to low-cut shapes where only 32 and 221 carry sixth weight."""
from itertools import combinations,combinations_with_replacement
from pathlib import Path
import numpy as np,sys,collections
p=Path(__file__).resolve().parent;e=[(1<<a)|(1<<b)for a,b in combinations(range(7),2)];tt=[sum(1<<i for i in x)for x in combinations(range(7),3)];WW=[127^(1<<i)for i in range(7)]+[127^t for t in tt]+e
C=[]
for z in combinations_with_replacement(range(7),5):
 c=tuple(1-z.count(i)for i in range(7));size=tuple(sorted((z.count(i)for i in range(7)if i in z),reverse=True));v=[s for s in range(128)if s.bit_count()<=3 and sum(c[i]for i in range(7)if s>>i&1)==1];v=np.array([sum(1-2*((s&q).bit_count()%2)for s in v)for q in WW],int);C.append((size,c,v))
D32=[(i,v)for i,(sz,c,v)in enumerate(C)if sz==(3,2)];d221=[next(v for sz,c,v in C if sz==(2,2,1)and c[j]==0)for j in range(7)]
O=[(z,v)for z in range(1)for v in [np.zeros(63,int)]];se=np.array([[int((t&x)==x)for x in e]for t in tt]);di=np.array([[int(x>>j&1)for x in e]for j in range(7)]);te=np.array([[int(t>>j&1)for j in range(7)]for t in tt]);ei=np.array([[int(x>>j&1)for j in range(7)]for x in e]);qsign=lambda v:1-2*((3&v).bit_count()%2);s4=np.array([qsign(127^t)for t in tt]);s2=np.array([qsign(k)for k in e]);A=np.array([1,1,0,0,0,0,0]);roots=[(i,tt.index(k|64))for i,k in enumerate(e)if not k&64]
for h in map(int,sys.argv[1:]or [5,4,3,2]):
 d=11-h
 for c,n,B0 in [(0,5,7),(1,3,8),(2,1,9),(0,4,11),(1,2,12)]:
  B=B0-h;H=25-2*h-2*B;counts=collections.Counter();seen=[]
  for L in combinations_with_replacement(D32,c):
   ha=sum((y for _,y in L),np.zeros(63,int))
   for ix in combinations_with_replacement(range(7),n):
    wh=ha+sum((d221[j]for j in ix),np.zeros(63,int));b2=wh[:7]+11+d-2*d*A-B+H;assert not np.any(b2%2);b=b2//2;counts['high']+=1
    if any(b>H)or any(b< -B) or sum(max(0,-x)for x in b)>2*B or sum(min(B,H-x)for x in b)<2*B:continue
    counts['marg']+=1;rig=wh[7:42]+11+d*s4-B+H-2*te@b
    if any(rig%4):continue
    parity=(rig//4)%2;D=np.zeros(21,int)
    for i,t in roots:D[i]=parity[t]
    if any((se@D)%2!=parity):continue
    counts['four']+=1;dm=(D+ei@(di@D))%2
    val=-11-d*s2+B+H-2*ei@b+4*dm
    if any((wh[42:]-val)%8):continue
    counts['two']+=1;seen.append(([i for i,v in L],ix,b.tolist(),dm.tolist()))
  print(h,c,n,B,H,dict(counts),'output',len(seen),flush=True)
  (p/f'boundary-h{h}-c{c}e{n}.txt').write_text('\n'.join(map(str,seen))+'\n')
