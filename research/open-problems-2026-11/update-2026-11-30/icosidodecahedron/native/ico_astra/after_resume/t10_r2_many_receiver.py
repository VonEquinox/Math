from t10_colored_receiver import *
from gamma_value_compatibility import valdata
from itertools import combinations
from collections import Counter
from pathlib import Path
from functools import lru_cache,reduce
from operator import or_
import json,sys,subprocess,tempfile
def perm(m,p):return sum(1<<p[j]for j in range(30)if m>>j&1)
def maximal(X):return sorted((a,b)for a,b in X if not any((r,s)!=(a,b)and a&r==a and b&s==b for r,s in X))
@lru_cache(None)
def colored(d):
 src=[]
 for k,d0 in [(0,0),(1,d),(2,d)]:
  R,X,F=valdata(d0)
  j=min(j for j in range(30)if d>>j&1)
  sg=[sum(a*b for a,b in zip(A[j],r))for r in R]
  X=[t&~d for t in F];id=[i for i,m in enumerate(X)if m and (m.bit_count()>=2 or k==0 and F[i].bit_count()>=2)]
  R=[sum(1<<a for a,b in enumerate(R[i])if b)for i in id]
  X=[X[i]for i in id];sg=[sg[i]for i in id]
  n=len(X);Z=set([(1<<n)-1])
  for j in range(30):
   if d>>j&1:continue
   t=sum(1<<i for i,v in enumerate(X)if v>>j&1);Z|={t&w for w in Z}
  W=set()
  for z in Z-{0}:
   if k>0 and not any(z>>i&1 and s*(1 if k==1 else -1)>0 for i,s in enumerate(sg)):continue
   a=reduce(or_,(p for i,p in enumerate(R)if z>>i&1),0)
   c=(1<<30)-1
   for i,u in enumerate(X):
    if z>>i&1:c&=u
   if c:W.add((a,c))
  # Retain strict color-specific necessary maximalization. Since any real
  # source uses ≥2 full columns, its set of primitive rows is in Z and its
  # own combination is contained in their full raw support.
  src.extend((k,a,c)for a,c in maximal(W))
 return src
def main():
 wantD=int(sys.argv[1])if len(sys.argv)>1 else 5
 wantK=int(sys.argv[2])if len(sys.argv)>2 else 6
 L=json.loads((P/'t10_r2_small_cycles.json').read_text())
 with tempfile.TemporaryDirectory(prefix='r2_many_')as directory:
  f=Path(directory)/'go';subprocess.run(['g++','-O3','-march=native',P/'t10_r2_many_receiver.cpp','-o',f],check=True)
  little=[]
  for d,n,m,js in L:
   if d.bit_count()!=wantD:continue
   if str(wantK) not in js:continue
   Q=colored(d);D=js[str(wantK)]
   print('D class',d,'orbit',n,'maximal raw rectangle counts by sign',Counter(c for c,r,t in Q),'D targets',len(D),flush=True)
   data=[*raw,d,len(Q),len(D),*(x for r in Q for x in r),*D]
   P0=subprocess.run([f],input=' '.join(map(str,data))+'\n',capture_output=True,text=True,check=True).stdout.splitlines()
   print(P0[-1],flush=True);little.extend(P0)
  (P/f't10_r2_many_{wantD}_{wantK}.dat').write_text('\n'.join(little)+'\n')
if __name__=='__main__':main()
