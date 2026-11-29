"""Exact positive-circuit hypergraph classes: adjacent pure same-sign projective symbols may coalesce without changing any positive circuit, including under cyclic re-rooting."""
from collections import Counter
from pathlib import Path
import sys
def key(x):
 a=[tuple(map(int,u.split(',')))for u in x.rstrip(';').split(';')];a=a+[(m,p)for p,m in a];L=[]
 def merge(x,y):return (not x[0]and not y[0])or(not x[1]and not y[1])
 for t in a:
  if L and merge(L[-1],t):L[-1]=tuple(x+y for x,y in zip(L[-1],t))
  else:L.append(t)
 if merge(L[0],L[-1]):L[0]=tuple(x+y for x,y in zip(L[0],L[-1]));L.pop()
 assert len(L)%2==0;test=len(L)//2;assert all(L[i+test]==L[i][::-1]for i in range(test))
 seq0=min(tuple(Q[i:]+Q[:i])for Q in (L,L[::-1])for i in range(len(L)));return seq0[:len(seq0)//2]
def reduce0(n):
 data={};ks=Counter()
 for s in Path(f'/tmp/ico_degen{n}.list').read_text().splitlines():
  z,g,size,*cir=s.split();a=key(g);idx=(int(z),a);d=int(size)
  if idx in data:assert data[idx][0]==d
  else:data[idx]=(d,0)
  data[idx]=d,data[idx][1]+1
 print('target',n,'condensed hypergraph shapes',len(data));o=[]
 for(z,a),(d,k)in sorted(data.items(),key=lambda x:(x[1][0],x[0])):
  sg=[];ids=[];g=z;C=[1<<i for i in range(z)]
  for t,(p,m)in enumerate(a):
   for sign,count in ((1,p),(-1,m)):
    for i in range(count):sg.append(sign);ids.append(t)
  for i in range(11-z):
   for j in range(i+1,11-z):
    if ids[i]==ids[j]and sg[i]!=sg[j]:C.append((1<<i|1<<j)<<z)
    for h in range(j+1,11-z):
     if ids[i]<ids[j]<ids[h]and sg[i]==sg[h]!=sg[j]:C.append((1<<i|1<<j|1<<h)<<z)
  assert len(C)==d;geo=''.join(str(p)+chr(97+m)for p,m in a);o.append(f'{z}_{geo}_{k} {d} '+ ' '.join(map(str,C)));ks[z,int(any(p*m for p,m in a))]+=1
 Path(f'/tmp/ico_degen{n}_unique.list').write_text('\n'.join(o)+'\n');print('zero/has opposite classes',dict(ks),'multiplicity check',sum(k for d,k in data.values()),flush=True)
if __name__=='__main__':reduce0(int(sys.argv[1]))
