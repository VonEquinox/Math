"""Independent vectorized proof for <=3 true cut edges on the 6-cube.
Only raw genuine maximal trace masks and the elementary harmonic bound enter.
No orbit selection, covering ILP, or precomputed Walsh fingerprints."""
from pathlib import Path
import itertools,collections,numpy as np
root=Path(__file__).resolve().parent;A=np.fromfile(root/'nonedge.bin','<u8')
V=[x for x in range(1,128) if x.bit_count()<=3];Y=np.array([sum(1<<i for i,v in enumerate(V) if v.bit_count()==p) for p in (1,2,3)],np.uint64)
F=np.array([sum(1<<i for i,v in enumerate(V) if (v&c).bit_count()%2) for d in (4,6) for c in range(1,128) if c.bit_count()==d],np.uint64)
kw=np.array([10,2,1]);w=np.bitwise_count(A[:,None]&Y).astype(np.int16)@kw;pc=np.bitwise_count(A).astype(np.int16);W=pc[:,None]-2*np.bitwise_count(A[:,None]&F).astype(np.int16);hi=pc==24;assert (np.sum(W[hi]!=0,axis=1)==1).all() and (W[hi,35:]==0).all();assert np.sum(W[hi]==24)==35 and np.sum(W[hi]==-24)==140 and (w[hi][np.max(W[hi],axis=1)==24]==30).all()
def go(ee):
 L=8*ee-9;slots=18-ee;cnt=collections.Counter();surv=collections.Counter();ic=None
 for q in range(0,L//4+1):
  bins={i:np.where(pc==i)[0] for i in sorted(set(pc.tolist())) if i<24}
  for sizes in itertools.combinations_with_replacement(sorted(bins),q):
   E=L-sum(24-n for n in sizes)
   if E<0:continue
   if q==0:
    # all marginals 7 since E<17; max Krawtchouk4 at a nonzero point is 3;
    # 35*7 cannot be <=3*E.
    assert E<17 and 35*7>3*E;cnt[q,E]+=1;continue
   assert E<12
   # Larger size classes (small atom count) first, so the last index can be batch tested.
   ds=tuple(sorted(sizes,reverse=True));prefix=[()];h=slots-q
   def R(i,js):
    if i==q-1:
     idx=bins[ds[-1]];idx=idx[(idx>=js[-1]) if i and ds[i-1]==ds[i] else np.ones(len(idx),bool)]
     base=sum((60-int(w[j])) for j in js);idx=idx[base+60-w[idx]<=51];cnt[q,E]+=len(idx)
     if not len(idx):return
     S=W[idx].astype(np.int16)+(np.sum(W[list(js)],axis=0,dtype=np.int16) if js else 0);R6=7+S[:,35:];ok=np.max(abs(R6),axis=1)<=E
     S=S[ok];idx=idx[ok];R6=R6[ok]
     if not len(idx):return
     # solve 7+S+24d in [-E,E] using floor/ceil, not a loop over potentials.
     F4=7+S[:,:35];dv=(E-F4)//24;ok=(abs(F4+24*dv)<=E).all(axis=1);F4=F4[ok]+24*dv[ok];dv=dv[ok];R6=R6[ok];idx=idx[ok]
     if not len(idx):return
     twice=h+np.sum(dv,axis=1);ok=(twice>=0)&(twice%2==0)&(twice>=2*np.sum(np.maximum(dv,0),axis=1))&(base+60-w[idx]+15*twice<=51);f=np.sum(F4[ok],axis=1);s=np.sum(R6[ok],axis=1)
     # Evaluate the global layer sum equations directly rather than use extrema.
     acc=np.zeros(len(f),bool)
     for a in range(E+1):
      for b in range(E+1-a):
       c=E-a-b;acc|=(f==-5*a-5*b+3*c)&(s==-5*a+3*b-c)
     surv[q,E]+=int(acc.sum());return
    for j in bins[ds[i]]:
     if i and ds[i-1]==ds[i] and j<js[-1]:continue
     R(i+1,js+(int(j),))
   R(0,())
 assert not any(surv.values());print('e',ee,'all',sum(cnt.values()),'integer-admissible low atom multisets including empty; no survivors. slots/excess',dict(sorted(cnt.items())))
for z in [2,3]:go(z)
