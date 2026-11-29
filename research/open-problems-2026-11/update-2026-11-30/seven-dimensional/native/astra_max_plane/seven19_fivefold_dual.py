"""For each surviving nine-sheet backbone find a single six-block/5D quotient and a nonnegative integer price whose total requirement cannot be met by ANY five non-origin real affine 5D hyperplanes. Certificates are self-contained via 2629 real 5D maximal traces. Nonseparated candidates are reported, not ruled out."""
from seven19_backbone_local import parts
from pathlib import Path
from itertools import permutations
import numpy as np,sys,json
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
P=Path(__file__).resolve().parent
def go(dr,pre='local4raw_'):
 t=Path(dr);v=np.array([[s>>i&1 for i in range(6)]for s in range(1,32)],dtype=np.int16);H=set();op=(P.parent/'astra_clifton4'/'real_orbits5.tsv').read_text().splitlines();
 for l in op:
  d,*a,_=map(int,l.split());co=tuple(a+[2*d-sum(a)]);V=np.array(sorted(set(permutations(co))),dtype=np.int16);y=(V@v.T==d);H|=set(map(tuple,y))
 assert len(H)==2629;A=np.array(sorted(H),dtype=np.int16);sp=np.array([[min((x:=sum(q[i]for i in range(5)if m>>i&1)),255^x)-1 for m in range(1,32)]for q in parts(6)],dtype=np.int32);assert len(sp)==266;T=np.load(t/'triples.npz');W=[T[q][:,:127]for q in 'abc'];D=T['d'][:127];b=len(W[2]);f=t/'fiveprices.json';good=json.loads(f.read_text())if f.exists()else {};cache=[np.array(z[1],dtype=np.int32)for z in good.values()];caps=[5*int((A@y).max())for y in cache];opp=0;uns=[];allq=0;B=csc_matrix(np.column_stack([A,-np.ones(len(A))]));E=np.r_[np.ones(31),0][None,:];
 for path in sorted(t.glob(pre+'*.i32')):
  c=int(path.stem[len(pre):]);cases=np.fromfile(path,dtype='<i4')
  for h in cases:
   allq+=1;k=str((c,int(h)));req=np.maximum(0,D-W[0][h//b]-W[1][c]-W[2][h%b])[sp];assert req.max()<=5
   if k in good:
    q,y=good[k];y=np.array(y);assert int(req[q]@y)>5*int((A@y).max());continue
   assert req.shape==(266,31)
   def chk(y):
    mx=5*int((A@y).max());rr=req@y-mx
    if rr.max()>0:
     j=int(rr.argmax());good[k]=[j,y.tolist()];f.write_text(json.dumps(good,separators=(',',':')));print('5D arbitrary-real residual LP strictly NO',c,h,j,'margin',int(rr[j]),flush=True);return True
    return False
   if any(chk(y)for y in cache):continue
   order=np.argsort(-(req**2).sum(axis=1));success=False
   for j in order:
    if max(req[j])==0:continue
    z=linprog(np.r_[-req[j].astype(float),5],A_ub=B,b_ub=np.zeros(len(A)),A_eq=E,b_eq=[1.],bounds=(0,None),method='highs');assert z.success;opp+=1
    if z.fun<-.000001:
     y=np.maximum(0,np.rint(z.x[:31]*100000)).astype(np.int32)
     if chk(y):cache.append(y);success=True;break
   if not success:uns.append((c,int(h)));print('no 5D LP separator',c,h,flush=True)
 print('all present',allq,'proved',allq-len(uns),'unseparated',uns,'LPs',opp,flush=True)
if __name__=='__main__':go(*sys.argv[1:])
