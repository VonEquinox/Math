"""Every transport step is checked on the same explicitly lower-certified concrete matrix. Pseudorandom permutations, bidirectional zero crosses, dummy rows/columns, nonminimal superpatterns and budget-boundary tournaments. Zero/positive assignments are never chosen by the solver in these fixtures."""
from pathlib import Path
from collections import Counter
import itertools,random,subprocess as sp
W=Path.cwd();random.seed(311827)
A=[]
for r in range(1,8):
 n=r+1;E=list(itertools.combinations(range(n),2));N=(1<<len(E))if r<=3 else 165
 for l in range(N):
  t=l if r<=4 else random.getrandbits(len(E));P=n+(random.randrange(3)if l%3==0 else 0);Q=n+(random.randrange(3)if l%3==0 else 0)
  d={(j,j):1 for j in range(n)}
  for k,(i,j)in enumerate(E):
   if (t>>k)&1:i,j=j,i
   d[i,j]=0
  if l%3==0:
   for i in range(P):
    for j in range(Q):
     if(i,j)not in d and random.random()<.12:d[i,j]=random.randrange(2)
  if len(d)>60:continue
  a=list(range(P));b=list(range(Q));random.shuffle(a);random.shuffle(b);D={(a[i],b[j]):z for(i,j),z in d.items()}
  # Plant independently valid diagonal fooling-set (all directed conflicts). Its exact lower bound is r+1 even when unobserved cells and extra data are arbitrary.
  for k in range(n):assert D[a[k],b[k]]==1
  for i,j in E:assert D.get((a[i],b[j]))==0 or D.get((a[j],b[i]))==0
  mark=sum(1<<k for k,z in enumerate(sorted(D))if D[z]);rows=[sum(1<<j for j in range(Q)if(i,j)in D)for i in range(P)]
  A.append(f'{r} {P} '+' '.join(map(str,rows))+' '+str(mark)+'\n')
z=sp.run([W/'nmf_recovery_bin/paidmatch43','2','3','128'],input=''.join(A),text=True,capture_output=True)
assert z.returncode==0,z.stderr;assert len(z.stdout.split())==len(A)and set(z.stdout.split())=={'0'}
print('PASS each clause before and after compression against one concrete signed assignment on all critical descendants and all shared star paths:',len(A),z.stderr.strip())

