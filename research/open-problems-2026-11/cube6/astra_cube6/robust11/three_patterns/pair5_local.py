from pathlib import Path
from itertools import combinations_with_replacement,combinations,product
from collections import Counter
import numpy as np,json
p=Path(__file__).resolve().parent;C=[tuple(1-z.count(i)for i in range(6))for z in combinations_with_replacement(range(6),4)];T=np.array([[sum(c[i]for i in range(5)if s>>i&1)==1 for s in range(32)]for c in C],dtype=np.int8);M=[i for i in range(1,32)if i!=3];A,B=zip(*combinations_with_replacement(range(len(C)),2));V=T[np.array(A)]+T[np.array(B)];allk=set(range(9))
for src in sorted(p.glob('pair5-unit-25-h*.json')):
 J=json.loads(src.read_text());rows=list(map(tuple,J['rows']));x=np.array(J['native_counts'],dtype=int);assert (x==T[[C.index(c)for c in rows]].sum(axis=0)).all()and min(x[M])>=11
 allk-=set(int(f.stem.split('h')[-1])for f in p.glob('pair5-unit-25-h*.json'))
 for i,j in combinations(range(25),2):
  y=x-T[C.index(rows[i])]-T[C.index(rows[j])];need=[s for s in M if y[s]<11];ok=(V[:,need]>=11-y[need]).all(axis=1)
  for h in sorted(allk):
   z=np.flatnonzero(ok&(V[:,3]+y[3]==h))
   if not len(z):continue
   u=z[0];rr=[r for t,r in enumerate(rows)if t not in(i,j)]+[C[A[u]],C[B[u]]];N=T[[C.index(c)for c in rr]].sum(axis=0);assert len(rr)==25 and int(N[3])==h and min(N[M])>=11;J={'dim':5,'q':3,'h':h,'rows':rr,'native_counts':N.tolist()};(p/f'pair5-unit-25-h{h}.json').write_text(json.dumps(J,indent=1)+'\n');allk.remove(h);print('VERIFIED radius-two five-dimensional h=',h,flush=True)
for f in sorted(p.glob('pair5-unit-25-h*.json')):
 J=json.loads(f.read_text());r=[tuple(x)for x in J['rows']];N=T[[C.index(c)for c in r]].sum(axis=0);assert len(r)==25 and N.tolist()==J['native_counts'] and N[0]==0 and N[3]==J['h'] and min(N[M])>=11
 print('native 25-plane 5D h=',J['h'],sorted(Counter(N[M]).items()))
