"""Directional fooling-set spectra: genuine hard examples in every rank 1..7, plus unrelated exact sufficient star constructions and row/col permutations. Compares unsaturated 3×3 mask verdicts to independent binary-rank obstruction enumeration. No floating point."""
from pathlib import Path
import random,itertools,subprocess as sp,collections
W=Path.cwd();random.seed(20261129);R=[];tags=[]
def put(k,row,tag):R.append((k,tuple(row)));tags.append(tag)
for r in range(1,8):
 n=r+1;E=list(itertools.combinations(range(n),2));count=1<<len(E) if r<=4 else 4400
 for t in range(count):
  q=t if r<=4 else random.getrandbits(len(E));a=[1<<i for i in range(n)]
  for h,(i,j)in enumerate(E):
   if q>>h&1:a[j]|=1<<i
   else:a[i]|=1<<j
  put(r,a,'fooling:min');
  if t%6==0:
   p=n+random.randrange(3);z=n+random.randrange(3);bb=a+[0]*(p-n)
   for k in range(p):
    for j in range(z):
     if random.random()<.11:bb[k]|=1<<j
   random.shuffle(bb);cols=list(range(z));random.shuffle(cols)
   put(r,[sum(1<<cols[j]for j in range(z)if (m>>j)&1)for m in bb],'fooling:mixed')
 # transitive and thick and balanced examples with a guaranteed multiple true obstruction set
 for t in range(80):
  q=list(range(n));random.shuffle(q);a=[sum(1<<j for j in q[k:])for k in range(n)]
  put(r,a,'fooling:chain')
# Nonnegative rank<=1 for every assignment iff edge graph is a star forest. Exhaust the entire 3x3 observation-power-set.
for a in itertools.product(range(8),repeat=3):
 hard=any((a[i]&a[h]&(1<<j))and (a[i]|(1<<j))!=(1<<j)and any(b!=i and (a[b]&(1<<j))for b in range(3))for i,h,j in itertools.product(range(3),range(3),range(3))) # independently enumerate actual row+column pairs containing a three-edge path
 hard=any((a[i]>>j&1)and(a[i]>>k&1)and(a[h]>>j&1)for i,h in itertools.permutations(range(3),2)for j,k in itertools.permutations(range(3),2))
 put(1,a,'forest:not'if hard else'forest:yes')
# An r×arbitrary full observation mask is trivially <=r, regardless of magnitudes.
for r in range(1,9):
 for k in range(100):
  p=random.randint(1,r);n=random.randint(3,12);put(r,[random.randrange(1<<n)for i in range(p)],'small:yes')
data=''.join(f'{k} {len(a)} '+' '.join(map(str,a))+'\n'for k,a in R);res=sp.run([W/'nmf_recovery_bin/actualcrit43','90'],input=data,text=True,capture_output=True,check=True);z=list(map(int,res.stdout.split()));assert len(z)==len(R)
for k,((r,a),tag,b)in enumerate(zip(R,tags,z)):
 if tag.startswith('fooling:')or tag=='forest:not':assert not b,(k,r,a,tag,b)
 else:assert b,(k,r,a,tag,b)
print('Verified',dict(collections.Counter(tags)),res.stderr.strip(),flush=True)
print('PASS all exact lower constructions, complete rank-one 3x3 universality and zero/empty shores',flush=True)

