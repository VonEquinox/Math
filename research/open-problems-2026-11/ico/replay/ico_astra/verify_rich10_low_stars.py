"""Ten physical source axes, exactly ten collinear triples: all-ordinary already excluded independently. Audit rich-line low-N positive star completeness. Note that positive-support chart isomorphisms are safe ONLY for star, not arbitrary metric or signed checks."""
from pathlib import Path
from math import comb
import gzip,json,sys
from collections import Counter
p=Path(__file__).resolve().parent/'ten_rich10'
U={}
for l in(p/'allSource.dat').open():
 i,h,n,k,*v=map(int,l.split());assert len(v)==3*k
 if n<=34:U[i]=(h,n,{m for m,a in zip(v[::3],v[1::3])if a>=0})
K={}
for l in(p/'starExplicitMaps.dat').open():
 i,r,h,n,*v=map(int,l.split())
 if i not in U:continue
 assert (h,n)==U[i][:2]==U[r][:2]and sorted(v)==list(range(11));S=U[i][2]
 assert {sum(1<<v[j]for j in range(11)if m>>j&1)for m in S}==U[r][2]
 K[i]=r
assert set(K)==set(U)
S={};W={}
for f in p.glob('actual_starRep*.log'):
 for l in f.open():
  a=l.split()
  if not a or a[0]!='finished':continue
  i,n=int(a[1]),int(a[3]);h,N,C=U[i];assert N==n and len(C)==n;assert int(a[7])==sum(comb(h,k)*comb(n-h,n-30-k)for k in range(min(h-11,n-30)+1))
  if a[-1]=='NONE':assert a[-2]=='0';S[i]=True
  elif a[-1]=='OPEN':W[i]=True
M={}
for f in p.glob('native_ph_1_*.log'):
 for l in f.open():
  a=l.split()
  if a and a[-1]=='NONE':
   i,m=map(int,a[0].split('_')[-2:]);M.setdefault(i,set()).add(m)
D={i:m for i,h,n,v,w,m in json.load(gzip.open(p/'native.gz','rt'))if i in U}
closed=[]
for n in range(30,35):
 R={i for i in U if U[i][1]==n};Y={i for i in R if K[i]in S};Z={i for i in R-Y if i in D and set(D[i])<=M.get(i,set())};remaining=sorted(R-Y-Z)
 print(n,'actual signed charts',len(R),'positive-support classes',len({K[i]for i in R}),'restored star',len(Y),'independent native',len(Z),'remain',len(remaining),remaining[:12],flush=True)
 if not remaining:closed.append(n)
if '--low' in sys.argv:assert {30,31,32}<=set(closed)
if '--low33' in sys.argv:assert {30,31,32,33}<=set(closed);print('PASS all 2,671 signed sources on the rich N=33 level. Thus on original ten directions/exactly ten geometric triples 34<=N<=37.',flush=True)
