from ten_ten_star_pool import rows,stars,canon
from pathlib import Path
import gzip,json
p=Path(__file__).resolve().parent;D=p/'ten_rich10';A=p/'ten_ten';O=p/'ten_eight';N=p/'ten_nine';X=rows(D);atlas={}
for scope,S in [('8e0',0),('8e2',2),('8e3',3),('8e4',4),('9',N),('10',A),('R10',D)]:
 if isinstance(S,int):
  de=S;R=json.load(gzip.open(O/(f'deg3_e{de}_native.gz'if de else'degree4_full_native.gz'),'rt'));B={}
  for k,w in R.items():
   C=w[0][1].split();n=int(C[1]);B[int(k)]=(11 if de else 12,n,list(map(int,C[2:2+n])))
  files=list(O.glob(f'fullstar_e{de}_*.log'))+([]if de else list(O.glob('star?.log')))
 else:B=rows(S);files=list(S.glob('nativeStar*.log'if S==N else'actual_star*.log'))
 for i in stars(B,files):
  h,n,c=B[i];K,g=canon(c);atlas[h,n,K]=(scope,i,g,c)
t={}
for i,(h,n,c)in X.items():
 K,q=canon(c);z=atlas.get((h,n,K));
 if z:
  s,j,g,u=z;tr=[g.index(x)for x in q];assert {sum(1<<tr[a]for a in range(11)if m>>a&1)for m in c}==set(u);t[i]=[s,j,tr]
(D/'star_pooled.json').write_text(json.dumps(t,separators=(',',':')));print('PASS true reconstructed incidence-only old star graphs',len(t),len(X),flush=True)
with(D/'star.dat').open('w')as f:
 for i,(h,n,c)in X.items():
  if i not in t and n<=36:print(i,0,0,0,'rich10',n,h,*c,file=f)
