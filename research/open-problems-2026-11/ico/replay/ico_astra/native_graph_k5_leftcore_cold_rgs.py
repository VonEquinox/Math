"""Compare two independent exhaustive orientation data sets, including every potentially unmarked (nonzero-height) source. RGS normalization is applied directly in increasing order of physical target ID; its canonical bijection is independent of signed/raw graph-mask enumeration."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import gzip,subprocess,sys,json
p=Path(__file__).resolve().parent;t=p/'nativeGraph/cal2';n,m=map(int,sys.argv[1:]);d=9-n-m;jj=json.load((t/'leftCoreProof.json').open());tar=set(jj['match'].values());
def canonical(s):
 w=s.split();ms=int(w[0]);a,b,*g=map(int,w[2:]);assert(n,m)==(a,b);I={};J={};
 for u,idx in sorted((tv,i)for i,tv in enumerate(g)if tv>=0):
  i,j=divmod(idx,m);I.setdefault(i,len(I));J.setdefault(j,len(J))
 cc=[-1]*(n*m)
 for u,tv in enumerate(g):
  if tv>=0:i,j=divmod(u,m);cc[I[i]*m+J[j]]=tv
 return (ms,*cc)
for l in range(d+1):
 k=10-l;old={canonical(q)for q in gzip.open(t/f'allSlotsE{n}{m}_{k}.dat.gz','rt')};new=set();stats=[]
 with gzip.open(t/f'coldLeftE{n}{m}_{k}.dat.gz','wt',compresslevel=2)as f:
  for j in combinations(sorted(tar),k):
   u=sum(1<<i for i in j);pr=subprocess.Popen(['/tmp/ico9sixpure/coldLeft',t/'leftCoreCycles.dat',t/'leftMarkCell.dat',str(n),str(m),str(u)],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True);c=0
   for s in pr.stdout:
    q=canonical(s);assert q not in new;new.add(q);f.write(s);c+=1
   assert pr.wait()==0;stats.append(c)
 assert old==new,(len(old),len(new),len(old-new),len(new-old));print('PASS independent all actual source slots RGS census',n,m,k,len(new),'total native masks',len(stats),flush=True)
