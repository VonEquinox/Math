"""Generate exact 4/6-Walsh and labelled-excess candidate systems for the seven true wedge profiles at p=6. Does not assume orientations of the true cuts or wedge; their high Walsh coefficients vanish."""
from six18_wedge6 import *
from pathlib import Path
from functools import cache
import sys,json
orig=Path(__file__).resolve().parent.parent/'astra_cube6/small';V=sorted(s for s in range(1,128)if s.bit_count()<=3);Y=np.array([[(s>>j)&1 for j in range(7)]for s in V]);FF=[s for s in range(1,128)if s.bit_count()in(4,6)]
@cache
def orient(s,allp):
 ids=H[s];assert len(ids)==1;d,w,*a=C[ids[0]];per=sorted(set(permutations(a)))if allp else [tuple(a)];res=[]
 for b in per:
  f=(Y@b==d);mask=sum(1<<j for j in np.flatnonzero(f).tolist());h=ds@b==d;res.append((mask,F4@h,F6@h))
 return res
def make(out,native_catalog=None):
 out=Path(out);out.mkdir(exist_ok=True,parents=True);init=np.fromfile(native_catalog or orig/'nonedge.bin',dtype='<u8');si={int(h):j for j,h in enumerate(init)};wd=C[-1];d,_,*aa=wd;h=Y@aa==d;s0=sum(1<<j for j in np.flatnonzero(h).tolist());assert s0 not in si and not any(F4@(ds@aa==d)) and not any(F6@(ds@aa==d));si[s0]=len(init);np.r_[init,np.uint64(s0)].tofile(out/'nonedge.bin')
 with (out/'all.in').open('w')as f:
  for ix,(e,L)in enumerate(rows):
   fixed=sorted(L,key=lambda s:-len(orient(s,True)));n=11-len(L);st=Counter();seen=set()
   for z in product(*(orient(s,i!=0)for i,s in enumerate(fixed))):
    s4=7+sum(v[1]for v in z);s6=7+sum(v[2]for v in z);st['generated']+=1
    if max(abs(s6))>sum(e):continue
    a=np.maximum(0,(s4-sum(e)+23)//24);b=(s4+sum(e))//24
    if np.any(a>b)or sum(a)>n or sum(b)<n:continue
    if not ok(*e,s4,s6):continue
    ks=tuple(map(int,s4))+tuple(map(int,s6));st['passes']+=1
    if ks in seen:continue
    seen.add(ks);ids=[si[s0]]+[si[v[0]]for v in z];print(len(ids),sum(e),0,*ids,*([0]*70),*map(int,s6[::-1]),file=f)
   print(ix,e,dict(st),'spectra',len(seen),flush=True)
if __name__=='__main__':make(*sys.argv[1:])
