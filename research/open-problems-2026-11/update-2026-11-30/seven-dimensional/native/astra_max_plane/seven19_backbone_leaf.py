"""Customized exact endpoint for each still locally allowed 9-row backbone. The remaining 5 true physical rows are 4 noncuts in the 4D quotient + one arbitrary, with no assumption that they have the same frequencies as other backbones."""
from seven19_matching_hull import init
from pathlib import Path
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
import numpy as np,sys,json,os,hashlib
def run(ty,dr,pre='local4raw_'):
 r=Path(dr);t=r/f'{ty}-triple-leaf';g=1 if ty=='P'else 2;D,W,cs,cent,ct,ora,ft,cf=init(ty,dr,-3,g);A,I,SR,G,LX=cf;src=sorted(t.glob(pre+'*.i32'));cases=[(int(f.stem[len(pre):]),int(h)//len(W[2]),int(h)%len(W[2]))for f in src for h in np.fromfile(f,dtype='<i4')];T=np.array([D-W[0][a]-W[1][j]-W[2][b]for j,a,b in cases],dtype='i');
 if not cases:print("no native leaves to check",flush=True);return
 openq=set(range(len(cases)));ds=[set(),set()];yy=sorted(t.glob('y*.json'));ys=[];frac=[]
 def val(y):
  b,s=ora(y)
  for i,j in enumerate(s):ds[i].add(j)
  return T@y-(5-g)*b[0]-g*b[1]
 val(np.zeros(len(D),dtype='i'))
 for f in yy:
  w=np.array(json.loads(f.read_text()),dtype='i');cp=val(w);openq-=set(np.flatnonzero(cp>0));ys.append(w)
 added=0;cache=r/f'{ty}-back-native-support'
 for source in [f'back-g{g}-m-3',f'back2-g{g}-m-3','back-g0-m-1','back-g1-m-1','back-g1-m0','back-g1-m1']:
  for f in (r/f'{ty}-{source}').glob('y*.json'):
   y=np.array(json.loads(f.read_text()),dtype='i');p=cache/hashlib.sha256(y.astype('<i4').tobytes()).hexdigest()
   if not p.exists():continue
   rec=json.loads(p.read_text());ds[0].add(rec[0][1]);ds[1].add(max(rec)[1]);margin=T@y-(5-g)*rec[0][0]-g*max(a for a,k in rec);nq=set(np.flatnonzero(margin>0))&openq
   if nq:(t/f'y{len(ys):05}.json').write_text(json.dumps(y.tolist(),separators=(',',':')));ys.append(y);openq-=nq;added+=len(nq)
 print('actual native five-sheet tails',len(cases),'pending',len(openq),'other previously priced',added,flush=True)
 for i,c in enumerate(cases):
  if i not in openq:continue
  for it in range(200):
   ids=[np.array(sorted(z),dtype=int)for z in ds];X=np.concatenate([ft(s)for s in ids]);n=len(X);eq=np.zeros((2,n+1));eq[0,:len(ids[0])]=1;eq[1,len(ids[0]):n]=1
   v=linprog(np.r_[np.zeros(n),1.],A_ub=csc_matrix(np.c_[-X.T,-np.ones(len(D))]),b_ub=-T[i],A_eq=csc_matrix(eq),b_eq=[5-g,g],bounds=(0,None),method='highs');assert v.success
   if v.fun<1e-8:frac.append(c);print('actual fractional endpoint',c,it,flush=True);break
   y=np.rint(-v.ineqlin.marginals*2e6).clip(0,None).astype('i');cp=val(y);nz=set(np.flatnonzero(cp>0))&openq
   if nz:(t/f'y{len(ys):05}.json').write_text(json.dumps(y.tolist(),separators=(',',':')));ys.append(y);openq-=nz;print('original-price NO',c,it,'new',len(nz),'open',len(openq),'min margin',int(cp[list(nz)].min()),flush=True)
   if i not in openq:break
 print('raw local candidates',len(cases),'certified exact native capacity NO',len(cases)-len(openq),'still open',[cases[i]for i in sorted(openq)],flush=True);(t/(pre+'unresolved.json')).write_text(json.dumps([cases[i]for i in sorted(openq)]))
if __name__=='__main__':run(*sys.argv[1:])
