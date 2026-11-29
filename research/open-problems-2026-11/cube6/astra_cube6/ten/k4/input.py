import numpy as np,itertools,sys,collections
from pathlib import Path
E=list(itertools.combinations(range(7),2));Q=[sum(1<<E.index(z)for z in itertools.combinations(t,2))for t in itertools.combinations(range(7),4)];H=np.fromfile('nonedge.bin','<u8');V=[v for v in range(1,128)if v.bit_count()<=3];L=np.array([sum(1<<i for i,v in enumerate(V) if v.bit_count()==n)for n in [1,2,3]],np.uint64);w=np.bitwise_count(H[:,None]&L).astype(np.int16)@np.array([10,2,1]);F=open(sys.argv[1]+'.in','w');t=collections.Counter();only=set(map(int,sys.argv[2:]))
for l in open('six10.graphs'):
 g,m,e,_,n,*d=map(int,l.split());n4=sum((m&z)==z for z in Q)
 if e not in only or not n4:continue
 ix=np.load(f'six10-col1/g{g}.npy');ix=ix[np.isin(w[ix],[45,46,48,60])];print(g,0,1,0,25-e,len(ix),*ix,file=F);t[e]+=1
print('K4 graph roots',t,flush=True)
