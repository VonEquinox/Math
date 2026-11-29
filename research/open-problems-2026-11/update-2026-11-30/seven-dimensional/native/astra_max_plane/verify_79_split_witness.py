"""Deterministic COMPLETE coefficient certificate in a prime field. The four
split-group variables have weights (1,2,2,3) or (1,2,3,4). Set the weight-one
variable to 1, then a full lower interpolation staircase of integer sites
interpolates every possible polynomial in the other three (Newton basis).
No directions or floating rank decisions. This alone does not lift to Q."""
from pathlib import Path
import json,math,sys,numpy as np,itertools
def shapes(k,D):
 cap=D//2
 out=[(a,b,c,d) for a in range(1+cap//2) for b in range(1+(cap-2*a)//3) for c in range(1+(cap-2*a-3*b)//4) for d in range(1+(cap-2*a-3*b-4*c)//5)]
 return np.array(sorted(out,key=lambda e:(sum(x*y for x,y in zip((2,3,4,5),e)),e)),dtype=np.int32)
def verify(C,p,typ,k=79,D=154):
 sh=shapes(k,D);w=sh@np.array([2,3,4,5]);maxd=k-1;levels=[l for l in range(k) if l>(D-typ)//2]
 norms=(2,2,3) if typ==2 else (2,3,4);N=0;TI=[pow(2*j,-1,p) if j else 0 for j in range(k)];pwtab=np.array([[pow(h,v,p) for v in range(1+maxd//2)] for h in range(p)],dtype='int64')
 for d in range(1+maxd//norms[2]):
  for c in range(1+(maxd-d*norms[2])//norms[1]):
   for b in range(1+(maxd-c*norms[1]-d*norms[2])//norms[0]):
    if typ==2:vs=((b+c-1)%p,(d+c-b)%p,(d+b*c)%p,(b*d)%p);R=[1,-4,16*b]
    else:vs=((b-1)%p,(c+b)%p,(d+c)%p,d%p);R=[1,4,16*b,-64*c,256*d]
    hh=[1]
    for j in range(1,k):hh.append(sum((i-2*j)*R[i]*hh[j-i] for i in range(1,min(j+1,len(R))))*TI[j]%p)
    z=C.copy()
    for j,u in enumerate(vs):z=z*pwtab[u,sh[:,j]]%p
    degw=np.bincount(w,weights=z,minlength=k).astype(np.int64)%p
    assert all(int(degw[:l+1]@hh[l::-1])%p==0 for l in levels),(typ,b,c,d)
    N+=1
 print('all split Newton sites',typ,norms,'layers',levels,'#sites',N,'PASS',flush=True)
 return N
if __name__=='__main__':
 k,D,p=79,154,173
 path=Path(sys.argv[1]); 
 if path.suffix=='.npy':
  M=np.load(path);js=np.flatnonzero(M[0]);assert len(js)
  C=M[:,js[0]].astype('int64')*pow(int(M[0,js[0]]),-1,p)%p
 else:
  h=json.load(open(path));assert (h['k'],h['D'],h['prime'])==(k,D,p);C=np.array(h['coefficients'],dtype='int64')
 assert C[0]==1 and len(C)==17633;sum(verify(C,p,typ,k,D) for typ in [2,4])
 if len(sys.argv)>2:json.dump(dict(k=k,D=D,prime=p,ordering='(weighted degree, lex (e2,e3,e4,e5))',coefficients=C.tolist()),open(sys.argv[2],'w'),separators=(',',':'))
 print('PASS genuine 79/154 white-nonzero polynomial over F173; NOT a characteristic-zero certificate.',flush=True)
