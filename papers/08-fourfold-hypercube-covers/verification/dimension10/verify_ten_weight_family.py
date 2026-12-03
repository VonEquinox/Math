"""Recompute each post-CRT true equality and rank; handle the omitted m=0,1 strata at the actual caps."""
from pathlib import Path
from collections import Counter
from sys import argv
D=Path(argv[1]);mode=argv[2]
if mode=='tight':W=[0,10000,1360,605,239,108]; O,E=146950,87000
elif mode in ['star','starhigh']:W=[0,120,28,7,3,2];O,E=2130,1268
else:raise ValueError(mode)
high=mode.endswith('high')
def rows(d,a):
 sums=[0]*1024; xx=[]
 for x in range(1,1024):
  k=x&(x-1);sums[x]=sums[k]+a[(x^k).bit_length()-1]
  if sums[x]==d:xx.append(x)
 return xx
def score(X): return sum(W[min(x.bit_count(),11-x.bit_count())]for x in X)
def rank(xx):
 B={}
 for x in xx:
  z=[x>>i&1 for i in range(10)]
  for i in range(10):
   t=z[i]
   if t:
    if i not in B:B[i]=[v*pow(t,-1,1009)%1009 for v in z];break
    z=[(u-t*v)%1009 for u,v in zip(z,B[i])]
 return len(B)
cnt=Counter();mx=0
for u in range(6 if high else 10):
 for q in range((6 if high else 10)-u):
  assert 'DONE q 'in (D/f'c_{q}_{u}.log').read_text()
  for line in(D/f'high_{q}_{u}.txt').read_text().splitlines():
   d,w,*a=map(int,line.split());assert len(a)==11 and a.count(0)==u and a.count(d)==q and sum(a)==2*d
   xx=rows(d,a);assert score(xx)==w and w>(820 if high else O if d%2 else E);r=rank(xx);cnt[r,d%2]+=1
   if r==10: mx=max(mx,w);print('MAXIMAL',d,w,a)
if not high:
 for q in range(12):
  for u in range(12-q):
   if q+u<10:continue
   a=[1]*q+[0]*u
   if len(a)==10:a+=[2-q]
   if sum(a)!=2 or a.count(0)!=u or a.count(1)!=q:continue
   w=score(rows(1,a));assert w<=O or (q,u)==(2,9)
print('rank strata',cnt,'genuine exception max',mx);assert mx==0;print('PASS',mode)
