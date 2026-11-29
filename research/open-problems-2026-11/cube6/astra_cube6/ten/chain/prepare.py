from itertools import permutations
from collections import defaultdict,Counter
from pathlib import Path
import numpy as np,sys
G=int(sys.argv[1]);F=Path(sys.argv[2]);VV=[x for x in range(1,128)if x.bit_count()<=3];raw=np.fromfile('nonedge.bin','<u8');ID={int(x):k for k,x in enumerate(raw)};alln=[]
for row in open('classes.txt'):
 d,w,*z=map(int,row.split())
 if w not in (45,46,48,60) or z==[0,0,0,0,0,1,1]:continue
 for a in sorted(set(permutations(z))):
  h=sum(1<<k for k,v in enumerate(VV)if sum(a[i] for i in range(7)if v>>i&1)==d);alln.append((w,a,ID[h],h))
assert len(alln)==1946;g,m,edges,_,_,*D=map(int,list(open('six10.graphs'))[G].split());assert g==G
V=np.array(VV);pc=np.bitwise_count(V);D=np.array(D);scores={}
for M in range(128):
 keys=V&M | (pc.astype(int)<<7);t=0
 for k in set(keys):
  sub=D[keys==k];t+=sum(sub)**2/len(sub)
 scores[M]=t
order=max(permutations(range(7)),key=lambda q:tuple(round(scores[sum(1<<q[j]for j in range(i))],8) for i in range(1,7)))
print('order',order,'native residual',Counter(D.tolist()),flush=True)
o=F.open('w');print(G,edges,25-edges,len(alln),*order,file=o);print(*D,file=o)
for w,a,i,h in alln:print(i,w,*a,h,file=o)
