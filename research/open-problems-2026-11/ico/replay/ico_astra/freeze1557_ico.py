from pathlib import Path
import json,collections
p=Path(__file__).resolve().parent;T=p/'ten_rich10';g={int(i):v[0]for i,v in json.load((T/'verifiedNative37.json').open()).items()};cl=set(g.values());A=set();open0=set()
for f in T.glob('native_ph_*.log'):
 for l in f.open():
  q=l.split()
  if not q or q[-1]not in('NONE','OPEN')or int(q[3])!=37:continue
  i,m=map(int,q[0].split('_')[-2:]);assert m==2047
  if q[-1]=='NONE':A.add(g[i])
  else:open0.add(g[i])
print('ten directions EXACTLY ten geometrical triple loci. At N=37',len(g),'signed sources,',len(cl),'native models, now genuine terminal exclusions',len(A),'covering',sum(i in A for i in g.values()),'raw remain',sum(i not in A for i in g.values()),'OPEN only',len(open0-A))
Z={};K={}
for f in T.glob('actual_starRep*.log'):
 for l in f.open():
  a=l.split()
  if a and a[0]=='finished':Z[int(a[1])]=a[-1]
for l in(T/'starExplicitMaps.dat').open():
 i,r,h,n,*v=map(int,l.split());K[i]=(r,h,n)
for n in (32,33,34):
 W={i:r for i,(r,h,z)in K.items()if z==n};print('STAR',n,'raw',len(W),'terminal necessary star exclusion',sum(Z.get(k)=='NONE'for k in W.values()),'provisional OPENS (physical phase separate)',sum(Z.get(k)=='OPEN'for k in W.values()),'yet to traverse',sum(k not in Z for k in W.values()))
