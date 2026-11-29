"""Raw actual rank-2 quotients on four projective lines only; preserve the physically SAME oriented ray (unlike condensation)."""
from itertools import combinations
from collections import Counter
from pathlib import Path
import sys
def gen(n,lo,hi,out):
 t=Path(f'/tmp/ico_gall{n}.dat').read_text().splitlines();h=3+int(t[2]);raw=[]
 for line in Path(f'/tmp/ico_degen{n}.list').read_text().splitlines():
  z,word,N,*old=line.split();z=int(z);N=int(N);w=[tuple(map(int,x.split(',')))for x in word.rstrip(';').split(';')]
  if len(w)!=4 or not lo<=N<=hi:continue
  C=sorted(map(int,old),key=lambda x:(x.bit_count(),x));M={v:i for i,v in enumerate(C)};nm='fourl'+str(z)+'_'+''.join(str(p)+chr(97+m)for p,m in w)
  ix=z;ray={}
  for i,(p,m)in enumerate(w):
   for k,a in enumerate((p,m)):
    for j in range(ix,ix+a):ray[j]=2*i+k
    ix+=a
  assert ix==11
  pairs=[(i,j)for i,j in combinations(range(z,11),2)if ray[i]==ray[j]];G=[]
  for i,j in pairs:
   D=[x^(1<<i|1<<j)if(x>>i^x>>j)&1 else x for x in C];assert set(D)==set(C);G.append([M[x]for x in D])
  raw.append((N,nm,C,G,pairs))
 raw.sort()
 with open(out,'w')as f:
  f.write('\n'.join(t[:h])+'\n'+str(len(raw))+'\n')
  for N,nm,C,G,p in raw:
   print(nm,N,*C,len(G),file=f)
   for g in G:print(*g,file=f)
   print(len(p),*(v for w in p for v in w),file=f)
 print(n,'actual four projective lines',len(raw),'circuit sizes',dict(sorted(Counter(a[0] for a in raw).items())),flush=True)
if __name__=='__main__':gen(*map(int,sys.argv[1:4]),sys.argv[4])
