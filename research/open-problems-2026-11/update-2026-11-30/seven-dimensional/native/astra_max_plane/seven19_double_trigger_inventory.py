"""All feasible collections of native two-trigger rows, without assuming a symmetric cover. Only 12 to 17 binary geometries survive the actual fold constraints in each of the four remaining non-perfect-matching 5-cut graphs. Enumerate every subset; calculate the minimum number of genuinely concrete rows needed across the five first contractions."""
from seven19_trigger_sources import gen,E,E7
from collections import Counter
from itertools import combinations,permutations
from pathlib import Path
import sys,json

def go(m,out=None):
 gs=[e for i,e in enumerate(E)if m>>i&1];old,R=gen(gs);old0=list(old);A=[(h,j[0])for h,j in sorted(R.items())if sum(z>=0 for z in j[0])>=2];assert all(sum(z>=0 for z in v)==2 for h,v in A);tri={sum(1<<E7.index(e)for e in combinations(s,2))for s in combinations(range(7),3)};bf=[set()for _ in range(5)];ct=Counter();row=[]
 def dfs(k,listed):
  if k==len(A):
   counts=[(a&~b).bit_count()for a,b in zip(old,old0)];base=len(listed)+sum(max(0,3-v)for v in counts)
   if base<=14:ct[(len(listed),base)]+=1;row.append([list(listed),counts])
   return
  dfs(k+1,listed);vs=A[k][1];add=[]
  for j,v in enumerate(vs):
   if v<0:continue
   u=1<<v;hh=old[j]
   if hh&u:return
   if any(((hh|u)&t)==t for t in tri):return
   add.append((j,u))
  for j,u in add:old[j]|=u
  listed.append(k);dfs(k+1,listed);listed.pop()
  for j,u in add:old[j]^=u
 dfs(0,[]);print('two-trigger graph',m,'binary row count',len(A),'feasible subsets',sum(ct.values()),'strong concrete-row thresholds',dict(sorted(Counter({r:sum(z for (p,q),z in ct.items()if q==r)for _,r in ct}).items())),flush=True)
 if out:Path(out).write_text(json.dumps({'rows':[hex(h)for h,v in A],'subsets':row},separators=(',',':')))
if __name__=='__main__':
 for s in sys.argv[1:]:go(int(s))
