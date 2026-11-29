from pathlib import Path
import itertools,collections,numpy as np
P=Path(__file__).resolve().parent;V=[x for x in range(1,128)if x.bit_count()<=3];iv={v:i for i,v in enumerate(V)};B=[tuple(collections.Counter(v)[i]for i in range(7)) for v in itertools.combinations_with_replacement(range(7),5)];B=sorted(B);idx={b:i for i,b in enumerate(B)};A=np.array([[sum(1-b[i] for i in range(7) if v>>i&1)==1 for v in V]for b in B],np.int16);rot=lambda x:((x<<1)&127)|(x>>6);seen=set();R=[]
for v in V:
 if v in seen:continue
 o=[];x=v
 for i in range(7):o.append(iv[x]);seen.add(x);x=rot(x)
 R.append(o)
F=[];done=set()
for b in B:
 if b in done:continue
 o=[]
 for _ in range(7):o.append(idx[b]);done.add(b);b=b[-1:]+b[:-1]
 F.append(o)
L=np.stack([A[o].sum(axis=0) for o in F]);assert len(F)==66 and len(R)==9;Y=L[:,[o[0]for o in R]];ww=np.array([(10,2,1)[V[o[0]].bit_count()-1] for o in R]);hist=collections.Counter();L0=collections.defaultdict(list)
for I in itertools.combinations_with_replacement(range(66),3):
 d=np.maximum(0,10-Y[list(I)].sum(axis=0))
 if d.max()>4 or (d@ww)*7>240:continue
 hist[d.max()]+=1;L0[tuple(d)].append(I)
print('21-plane cyclic cores out of 50116','passed harmonic & point bounds',hist,'distinct demands',len(L0),flush=True)
w=open('cyc10-core21.in','w')
for d,ls in L0.items():print(*d,len(ls),*ls[0],file=w)
y=open('cyc10-orbit.dat','w');print(len(R),len(F),file=y)
for o in R:print(*o,file=y)
for o in F:print(*o,file=y)
with open('cyc10-unit.dat','w') as f:
 for j,row in enumerate(A):print(''.join(str(x)for x in B[j]),sum(1<<i for i,v in enumerate(row)if v),file=f)
