from ten_ten_star_pool import rows,stars
from pathlib import Path
import gzip,json
p=Path(__file__).resolve().parent;d=p/'ten_rich10';t=p/'ten_ten';y=p/'ten_nine';o=p/'ten_eight'
with(d/'compactStarInput.dat').open('w') as w:
 for scope,r in [('old9',y),('old10',t),('old8e0',0),('old8e2',2),('old8e3',3),('old8e4',4)]:
  if isinstance(r,int):
   de=r;T=json.load(gzip.open(o/(f'deg3_e{de}_native.gz'if de else'degree4_full_native.gz'),'rt'));X={}
   for k,z in T.items():
    c=z[0][1].split();N=int(c[1]);C=list(map(int,c[2:2+N]));X[int(k)]=(sum(m.bit_count()==3 for m in C),N,C)
   del T;fs=list(o.glob(f'fullstar_e{de}_*.log'))+([]if de else list(o.glob('star?.log')))
  else:X=rows(r);fs=list(r.glob('nativeStar*.log'if r==y else'actual_star*.log'))
  for i in stars(X,fs):h,n,c=X[i];print(scope,i,h,n,*c,file=w)
  del X
 for l in(d/'allSource.dat').open():
  i,h,n,sz,*v=map(int,l.split());V=[m for m,a,b in zip(v[::3],v[1::3],v[2::3])if a>=0];assert len(V)==n;print('rich',i,h,n,*V,file=w)
