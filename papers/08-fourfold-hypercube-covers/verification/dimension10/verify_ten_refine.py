from pathlib import Path
import sys,collections
D=Path(sys.argv[1]);mode=sys.argv[2]if len(sys.argv)>2 else 'general';W=[0,10000,1360,605,239,108];M=9 if mode=='general'else 5;cnt=collections.Counter()
for u in range(M+1):
 for q in range(M+1-u):
  file=D/f'high_{q}_{u}.txt';assert file.exists() and 'DONE q 'in(D/f'c_{q}_{u}.log').read_text()
  for l in file.read_text().splitlines():
   d,w,*a=map(int,l.split());assert len(a)==11 and a.count(0)==u and a.count(d)==q and sum(a)==2*d
   xx=[x for x in range(1,1024)if sum(z for i,z in enumerate(a[:10])if x>>i&1)==d];assert w==sum(W[min(x.bit_count(),11-x.bit_count())]for x in xx)
   rows={}
   for x in xx:
    z=[x>>i&1 for i in range(10)]
    for i in range(10):
     if z[i]:
      if i not in rows:rows[i]=[v*pow(z[i],-1,1009)%1009 for v in z];break
      k=z[i];z=[(b-k*c)%1009 for b,c in zip(z,rows[i])]
   cnt[len(rows),d%2]+=1
   if len(rows)==10:print('TRUE MAXIMAL',q,u,d,w,a);raise SystemExit(1)
if mode=='general':
 for q in range(12):
  for u in range(12-q):
   if q+u<10:continue
   a=[1]*q+[0]*u
   if len(a)==10:a+=[2-q]
   if sum(a)!=2 or a.count(0)!=u or a.count(1)!=q:continue
   w=sum(W[min(x.bit_count(),11-x.bit_count())]for x in range(1,1024)if sum(z for i,z in enumerate(a[:10])if x>>i&1)==1);assert w<=147500 or (q,u)==(2,9)
print('PASS',mode,dict(cnt))
