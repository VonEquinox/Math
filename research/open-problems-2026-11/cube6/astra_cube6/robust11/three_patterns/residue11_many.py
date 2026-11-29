"""Native multimarker construction: LLL suggests short signed directions, but all published claims use literal native multiplicities."""
from pathlib import Path
p=Path(__file__).resolve().parent
exec((p/'puncture_short_kernel.py').read_text().split('n=len(Cs);rng=')[0])
n=len(Cs);rng=np.random.default_rng(452);o=rng.permutation(n);T=LLL(np.c_[np.eye(n,dtype=int),60*M.T][o].copy());D=T[np.max(abs(T[:,n:]),axis=1)==0,:n];A=T[np.max(abs(T[:,n:]),axis=1)>0];assert len(D)==96 and len(A)==60 and not np.any(M@D.T)
ids=sl.qr(M.T.astype(float),pivoting=True)[2][:60];G=A[:,n:]//60;iv=np.linalg.inv(G[:,ids].T);u,N,qr=GS(D);P=np.sign((qr*D).sum(axis=1))*np.sqrt(N);deck=np.array([b for c,b,x in q['rows']])
Z=[];L=(p/'pair-pure-survivors.txt').open()
for i in range(3200):
 l=L.readline();E=np.bincount([V.index(int(s))for s in l.split()[2:]],minlength=62)
 if not i%47:Z.append(E)
basis=D
best=10000
for k in (71,131,191):
 hit=False
 for e in Z:
  y=k+e;w=np.rint(iv@y[ids]).astype(int);v=w@A[:,:n];assert np.array_equal(M@v,y);mean=deck*(k/360)
  for j in range(len(D)-1,-1,-1):v-=round((qr[j]@(v-mean))/P[j])*D[j]
  assert np.array_equal(M@v,y);tr=np.r_[D,-D];local=min(v)
  for cycle in range(20):
   for rep in range(40):
    zz=v+tr;bad=np.maximum(-zz,0);out=(bad**2).sum(axis=1)*12+(np.minimum(zz-0.3,0)**2).sum(axis=1)+.008*((zz-mean)**2).sum(axis=1)
    i=out.argmin();old=12*(np.maximum(-v,0)**2).sum()+(np.minimum(v-.3,0)**2).sum()+.008*((v-mean)**2).sum()
    if out[i]>=old-.0001:break
    v=zz[i]
    if min(v)>=0:break
   if min(v)>=0:
    assert np.array_equal(M@v,y) and v.sum()==(29*k+11)//12
    print('verified native',k,int(v.sum()),'max',int(max(v)),flush=True);hits=[sum(int(t)*row(s,c)for c,t in zip(Cs,v))for s in range(64)];(p/f'pair-strict-cover-k{k}-m{int(v.sum())}.json').write_text(json.dumps(dict(k=k,m=int(v.sum()),rows=[(list(c),int(t))for c,t in zip(Cs,v)if t],hits=hits)));hit=True;break
   # Toss one or two short exact-kernel moves before retracing.
   for _ in range(2):v+=tr[rng.integers(len(tr))]
  if hit:break
 if hit:break
 print('no local witness among',len(Z),'targets at',k,flush=True)
