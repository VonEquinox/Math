"""Uniform m-cover lift: from dimension n-1 to n, exact nk at size nM+k when input exactly k.
Writes the optimal n=7,k=140 cover using the independently supplied n=6,k=20 cover."""
from collections import Counter
from pathlib import Path
import json
def counts(n,H):
 return [sum(c for v,c in H.items()if sum(v[j]for j in range(n)if s>>j&1)==1)for s in range(1<<n)]
def lifted(H):
 m=len(next(iter(H)));n=m+1;v=counts(m,H);assert v[0]==0 and len(set(v[1:]))==1
 k=v[1];R=Counter()
 for j in range(n):
  for v,c in H.items():R[v[:j]+(0,)+v[j:]]+=c
 R[(1,)*n]+=k
 assert counts(n,R)==[0]+[n*k]*((1<<n)-1)
 return R
if __name__=='__main__':
 p=Path(__file__).parent;C=json.loads((p.parent/'astra_cube6/cover-20-49-cyclic.json').read_text());H={tuple(1-int(x)for x in s[:6]):v for s,v in C.items()}
 R=lifted(H);assert sum(R.values())==363;out=dict(n=7,k=140,size=363,uniform=True,planes=[dict(normal=list(c),multiplicity=v)for c,v in sorted(R.items())]);(p/'certificate_examples/first_period_n7_k140.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
 print('n=7,k=140,native count at origin 0, all 127 nonzero points exactly 140; size',sum(R.values()),'types',len(R))
