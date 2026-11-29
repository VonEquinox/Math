"""Cross-SCOPE star transfer: here an exactly ten SIMPLE-line same-oriented source can be rejected through a different incidence stratum only for a complete slot-isomorphic POSITIVE-support HYPERGRAPH and an actual fully exhausted facet-star program. The program reads just N,h,c[0..N-1], not chart signs, preventing an invalid rank transfer."""
from ten_nine_star_iso import canon
from pathlib import Path
import gzip,json,math
P=Path(__file__).resolve().parent;D=P/'ten_ten';O=P/'ten_eight';N=P/'ten_nine'
def rows(R):return {i:(h,n,list(map(int,T[0].split()[1:1+n])))for i,h,n,T,w,g in json.load(gzip.open(R/'native.gz','rt'))}
def stars(data,files):
 S=set()
 for f in files:
  for l in f.open():
   a=l.split()
   if a and a[0]=='finished'and a[-1]=='NONE':
    i,n=int(a[1]),int(a[3]);h,N,C=data[i];assert N==n and int(a[7])==sum(math.comb(h,k)*math.comb(n-h,n-30-k)for k in range(min(h-11,n-30)+1));S.add(i)
 return sorted(S)
def setup():
 X=rows(D);Y=rows(N);atlas={}
 for scope,data,files in [('10',X,list(D.glob('actual_star*.log'))),('9',Y,list(N.glob('nativeStar*.log')))]:
  for i in stars(data,files):
   h,n,c=data[i];K,pm=canon(c);atlas[h,n,K]=(scope,i,pm,c)
 for de in (0,2,3,4):
  r=json.load(gzip.open(O/(f'deg3_e{de}_native.gz'if de else'degree4_full_native.gz'),'rt'));T={}
  for k,w in r.items():
   C=w[0][1].split();n=int(C[1]);T[int(k)]=(11 if de else 12,n,list(map(int,C[2:2+n])))
  fs=list(O.glob(f'fullstar_e{de}_*.log'))+([]if de else list(O.glob('star?.log')))
  for i in stars(T,fs):
   h,n,c=T[i];K,pm=canon(c);atlas[h,n,K]=(f'8e{de}',i,pm,c)
 ans={}
 for i,(h,n,c)in X.items():
  k,pm=canon(c);e=atlas.get((h,n,k))
  if not e:continue
  scope,j,q,old=e;g=[q.index(v)for v in pm];assert {sum(1<<g[t]for t in range(11)if s>>t&1)for s in c}==set(old);ans[i]=[scope,j,g]
 (D/'star_pooled.json').write_text(json.dumps(ans,separators=(',',':')));print('PASS complete incidence-only star transfers from actual verified records',len(ans),'of',len(X),flush=True)
def prep(lo,hi):
 X=rows(D)
 with(D/'star.dat').open('w')as f:
  for i,(h,n,c)in X.items():
   if lo<=n<=hi:print(i,0,0,0,'ten10',n,h,*c,file=f)
if __name__=='__main__':setup();prep(30,34)
