"""Integer conservative cone for combined capacity prices. Maximize the weighted sum ON EACH SAME candidate bundle instead of summing separate maxima. Gamma of a rounded-down convex combination is rigorously bounded by the same weighted sum of the original integer per-sheet capacities; independent cold validator re-prices on original eight-million-row atlas."""
from pathlib import Path
import json,sys,numpy as np
from scipy.optimize import linprog
from seven19_response_hull import data
def go(r,base):
 g=186679296;H,X,D,gps,rs=data(g);f=Path(base);P=np.loadtxt(f,skiprows=1,dtype=np.int64);ga=np.loadtxt(str(f)+'.caps',dtype=np.int64).reshape(-1);assert len(P)==len(ga);dom={m for m,L,w in np.loadtxt(str(f)+'.remaining',dtype=np.int64).reshape(-1,3)if L<=4};rs=[z for z in rs if z[0]in dom];out=r/f'cone-{g}';out.mkdir(exist_ok=True);xx=X@P.T;dx=D@P.T;newqs=[];ctr=0;open=[]
 # the discrete whole-family maximum of a combined price; propagate any strictly verified improvement to all remaining M.
 def ptest(y,ub):
  v=X@y;G=np.array([0 if not k else int(v[h].sum(axis=1).max())if len(h)else -10**12 for k,h in gps]);rhs=D@y;got=set()
  for m,c,igs,k,w in rs:
   if m not in dom:continue
   if rhs-v[c].sum()-G[igs].sum()>k*ub:got.add(m)
  dom.difference_update(got);return len(got)
 for m,c,igs,k,sz in rs:
  if m not in dom:continue
  # iterate separation within a finite list of pre-valued whole bundles. A positive surrogate objective is never reported unless the exported integer price works.
  dr=dx-xx[c].sum(axis=0)-k*ga;counts=[gps[i][0] for i in igs];act=[{0}for i in igs];wts=[xx[gps[i][1]].sum(axis=1)if gps[i][0]else np.zeros((1,len(P)),'i8')for i in igs];success=False
  for turn in range(80):
   bl=[]
   for j in range(5):
    if not counts[j]:continue
    t=wts[j][list(act[j])];gg=np.zeros((len(t),5));gg[:,j]=-1;bl.append(np.c_[t/200000,gg])
   if not bl:zz=np.zeros(len(P));zz[np.argmax(dr)]=1;theta=np.zeros(5)
   else:
    bb=np.vstack(bl);o=linprog(np.r_[-dr/200000,[int(s>0)for s in counts]],A_ub=bb,b_ub=np.zeros(len(bb)),A_eq=[np.r_[np.ones(len(P)),np.zeros(5)]],b_eq=[1],bounds=(0,None),method='highs-ds');assert o.success
    if o.fun>=-1e-9:break
    zz=o.x[:len(P)];theta=o.x[len(P):]
   a=np.maximum(0,np.rint(zz*1000000)).astype('i8');sm=a.sum();y=(a@P*4//sm).astype('i8');ub=int((a@ga)*4//sm)
   ng=ptest(y,ub)
   if ng:
    dest=out/f'p{len(list(out.glob("p*.json"))):05d}.json';dest.write_text(json.dumps(y.tolist(),separators=(',',':')));ctr+=1
   if m not in dom:success=True;break
   changed=False
   for j,ts in enumerate(wts):
    if not counts[j]:continue
    ww=ts@zz/200000;ids=np.flatnonzero(ww>theta[j]+1e-8);ch=[int(s)for s in ids[np.argsort(-ww[ids])[:22]]if int(s)not in act[j]]
    if ch:act[j].update(ch);changed=True
   if not changed:break
  if not success:open.append(m)
  if len(open)%30==0 and not success or success and ctr%30==0:print('joint price-cone',m,success,'still',len(dom),'new',ctr,flush=True)
 print('pure positive-capacity cone complete from',len(rs),'to',len(dom),'extra integer prices',ctr,flush=True);(out/'remaining').write_text('\n'.join(map(str,sorted(dom))))
if __name__=='__main__':go(Path(sys.argv[1]),sys.argv[2])
