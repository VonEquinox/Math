"""Positive witness engine. Floating column-pivot suggestions are accepted only after exact integer reconstruction at native points."""
from punctured_strict_residue_primal import *
import scipy.linalg as sl,sympy as sp
V=[s for s in range(64) if s not in(0,3)];M=np.array([[row(s,c)for c in C]for s in V]);rs=sorted(sl.qr(M.T.astype(float),pivoting=True)[2][:60]);F=M[rs];rng=np.random.default_rng(667)
sh=[tuple(map(int,l.split()[3:10]))for l in (p/'pair-double-orbits.txt').read_text().splitlines()if l.startswith('G')];cc=[4,2,6,2,5,28,1,10,10];pos=np.array([cc[sh.index(tuple(sorted(c[:2])+sorted(c[2:])))]for c in C],int);assert (M@pos==360).all() and pos.sum()==870
ys=[]
with(p/'pair-pure-survivors.txt').open()as f:
 for i,l in enumerate(f):
  if i==5000:break
  if i%17:continue
  y=np.full(62,11)
  for v in l.split()[2:]:y[V.index(int(v))]+=1
  ys.append(y)
Y=np.array(ys).T;best=1e20
def store(v,y):
 global best
 assert np.array_equal(M@v,y) and v.sum()==27
 t=max(0,int(((-v+pos-1)//pos).max()));score=(t,int(np.sum(np.minimum(v,0)**2)))
 if t<best:
  best=t;gg=v+t*pos;K=11+360*t;mm=27+870*t;assert min(gg)>=0 and (M@gg>=K).all() and gg.sum()==mm==(29*K+11)//12
  print('better cert',K,mm,'depth',t,'deficit norm',score[1],flush=True);(p/'pair-residue11-sparse-lift.json').write_text(json.dumps(dict(k=K,m=mm,depth=t,rows=[(list(c),int(ff),int(z))for c,ff,z in zip(C,pos,v)],demands=y.tolist())))
 return score
for it in range(60):
 cols=sl.qr(F*(0.5+rng.random(len(C)))[None,:],pivoting=True)[2][:60];iv=np.linalg.inv(F[:,cols]);step=0
 while step<80:
  A=iv@F;af=abs(A);cand=np.argwhere((af>1e-6)&(af<0.99999))
  if not len(cand):break
  if rng.random()<.5:u,j=cand[af[cand[:,0],cand[:,1]].argmin()]
  else:u,j=cand[rng.integers(len(cand))]
  cols[u]=j;iv=np.linalg.inv(F[:,cols]);step+=1
 A=iv@F;delta=np.linalg.norm(A-np.rint(A),np.inf);X=iv@Y[rs];xx=np.rint(X).astype(int);hits=np.nonzero(np.max(abs(X-xx),axis=0)<1e-5)[0];
 if it%4==0:print('basis',it,'swaps',step,'nonintegrality',round(delta,4),'passing',len(hits),'basis magnitude',round(abs(A).max(),2),flush=True)
 if not len(hits):continue
 J=np.array([j for j in range(len(C))if j not in set(cols)]);ok=np.max(abs(A[:,J]-np.rint(A[:,J])),axis=0)<1e-5;B=J[ok];D=np.zeros((len(B),len(C)),int);D[:,cols]=-np.rint(A[:,B]).astype(int).T;D[np.arange(len(B)),B]=1
 assert not (M@D.T).any()
 if len(B)==96 and abs(D).max()<100000:
  try:D=np.array(sp.Matrix(D.tolist()).lll().tolist(),dtype=int);assert not (M@D.T).any()
  except (AssertionError,OverflowError):pass
 for h in hits[::max(1,len(hits)//10)]:
  v=np.zeros(len(C),int);v[cols]=xx[:,h];y=Y[:,h];score=store(v,y)
  for run in range(6):
   if run:v+=D[rng.integers(len(D))]*rng.choice((-1,1))
   for rep in range(750):
    # squared shortfall relative to a small real uniform proportion; exact v always stays in fibre
    obj=lambda z:(np.minimum(z+pos[None,:]*.4,0)**2).sum(axis=-1)+.01*(z**2).sum(axis=-1)
    Z=np.vstack((v+D,v-D));o=obj(Z);j=o.argmin()
    if o[j]>=obj(v[None,:])[0]-.0001:break
    v=Z[j]
   score=store(v,y)
 if best<=1:break
