"""Face-family necessity for exact uniform quotient, given the subset J of section circuits that map to target vertices (unselected circuit images may be interior)."""
from gale_types import *
from collections import Counter
def census(n):
 t=ordertypes();LIM=1<<11
 for s,C in sorted(t.items(),key=lambda x:len(x[1])):
  N=len(C);d=N-n
  if d<0 or d>2:continue
  C=[sum(1<<v for v in c)for c in C];Faces={sum(1<<i for i,c in enumerate(C)if c&k==c)for k in range(LIM)};prof=Counter();sumstats=Counter()
  for exc in combinations(range(N),d):
   J=((1<<N)-1)^sum(1<<i for i in exc);F={x&J for x in Faces};u=Counter(x.bit_count()for x in F);need={3:20,5:12}if n==30 else{4:30};ok=all(u[p]>=v for p,v in need.items())and u[2]>=60;sumstats[ok]+=1;prof[tuple(u[k]for k in (2,3,4,5))]+=1
  print(n,s,N,'J face count passes',dict(sumstats),'examples',list(prof.items())[:5],flush=True)
if __name__=='__main__':census(int(sys.argv[1]))
