"""Numerical nearest-plane seeds only; never used negatively. Check each signed seed against each of the 62 physical incidence equations."""
from pathlib import Path
p=Path(__file__).resolve().parent
exec((p/'residue11_many.py').read_text().split('Z=[];L=')[0])
import random
cols=json.loads((p/'touch-coefficients.json').read_text());hmat=np.array([[row(s,c)for c in cols]for s in V]);lines=(p/'touch-k26-h2.dat').read_text().splitlines();random.Random(28037).shuffle(lines);out=open(p/'signed26-seeds.dat','w')
for l in lines:
 a=list(map(int,l.split()[1:]));k,h,dd,lx=a[:4];E=a[4:4+lx];rs=a[5+lx:];assert len(rs)==a[4+lx]
 y=np.full(62,k)+np.bincount([V.index(s)for s in E],minlength=62)-hmat[:,rs].sum(axis=1)
 w=np.rint(iv@y[ids]).astype(int);v=w@A[:,:n];assert np.array_equal(M@v,y);mean=deck*k/360
 for j in range(len(D)-1,-1,-1):v-=round((qr[j]@(v-mean))/P[j])*D[j]
 assert np.array_equal(M@v,y)and int(v.sum())+len(rs)==63
 rx=E+[128+i for i in rs];print(k,len(rx),*rx,*v,file=out,flush=True)
print('verified signed physical seeds',len(lines),flush=True)
