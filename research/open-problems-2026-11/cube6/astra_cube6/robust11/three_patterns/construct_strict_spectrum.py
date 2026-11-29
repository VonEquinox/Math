"""Unimodular LLL suggestions; positive certificates use only integer native incidence records, not the optimization."""
from pathlib import Path
p=Path(__file__).resolve().parent
exec((p/'residue11_many.py').read_text().split('Z=[];L=')[0])
import json,sys
src=sys.argv[1];out=p/'strict_spectrum';out.mkdir(exist_ok=True);q0={}
for l in (p/src).read_text().splitlines():
 q=l.split();k,R,P1,T1=map(int,q[1:5]);E0=tuple(sorted(map(int,q[5:])));q0[k]=q0.get(k,set())|{E0}
tr=np.r_[D,-D];rrf=np.random.default_rng(12874)
for s in list(q0):
 for k in ([s+int(t)for t in sys.argv[2].split(',')]if len(sys.argv)>2 else[s+180,s+120,s+60,s]):
  if k<=0:continue
  r=(29*k+11)//12+int(k%60 in (7,12,19,24,31,36,43,48));fn=out/f'k{k}-m{r}.json'
  if fn.exists():continue
  for e in sorted(q0[s]):
   E=np.zeros(62,dtype=int)
   for v0 in e:E[V.index(v0)]+=1
   y=k+E;w=np.rint(iv@y[ids]).astype(int);v=w@A[:,:n];assert np.array_equal(M@v,y);mean=deck*(k/360)
   for j in range(len(D)-1,-1,-1):v-=round((qr[j]@(v-mean))/P[j])*D[j]
   for cyc in range(4):
    if min(v)>=0:break
    for z in range(32):
     zz=v+tr;bad=np.maximum(-zz,0);o=(bad**2).sum(axis=1)*12+(np.minimum(zz-.3,0)**2).sum(axis=1)+.008*((zz-mean)**2).sum(axis=1)
     j=o.argmin();old=12*(np.maximum(-v,0)**2).sum()+(np.minimum(v-.3,0)**2).sum()+.008*((v-mean)**2).sum()
     if o[j]>=old-.0001:break
     v=zz[j]
     if min(v)>=0:break
    if min(v)>=0:break
    for _ in range(2):v+=tr[rrf.integers(len(tr))]
   if min(v)<0:continue
   R=[cs for cs,b in zip(Cs,v)for _ in range(int(b))];H=[sum(row(a,c)for c in R)for a in range(64)];assert len(R)==r and H[0]==H[3]==0 and [H[i]for i in V]==list(y)
   fn.write_text(json.dumps(dict(k=k,m=r,rows=R,actual_h=0,group='lattice',hits=H),separators=(',',':')));print('NATIVE',k,r,'marks',e,'max',max(v),flush=True);break
