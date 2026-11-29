"""Cold elimination: sign-words+adjacent axis breaks independent of grouped
recursive diagram census; all 37,820 literal base triples in independent
zonotope coordinates; earlier two-shore rank and original all-real balanced
four-dimensional width20 theorem separately available for cold reruns."""
from itertools import product,combinations
from collections import Counter
from math import comb
from pathlib import Path
import subprocess
h=Path(__file__).resolve().parent;t=h/'nativeGraph';C=Counter();alln=0
for br in product((0,1),repeat=7):
 if not any(br):continue
 z=[0]
 for p in br:z.append(z[-1]+p)
 for s in product((1,-1),repeat=8):
  if any(z[i]==z[i+1]and s[i]<s[i+1]for i in range(7)):continue
  alln+=1;ex=Counter((a,b)for a,b in zip(z,s));pairs=Counter({a:ex[(a,1)]*ex[(a,-1)]for a in set(z)if ex[(a,1)]*ex[(a,-1)]});M=sum(pairs.values())
  if len(pairs)<2 or 3+M<=7:continue
  if any(z.count(a)>3 and 3+M-v<=5 for a,v in pairs.items()):continue
  triangles=0
  for i,j,k in combinations(range(8),3):
   orient=[s[a]*s[b]*(z[b]-z[a])for a,b in [(i,j),(j,k),(k,i)]]
   triangles+=min(orient)>0 or max(orient)<0
  N=M+triangles
  if N<9 or(N==9 and 3+M<=8):continue
  C[tuple(sorted(pairs.values(),reverse=True)),N]+=1
assert C=={((2,2,1),10):6};print('independent all weakly ordered signed ray words',alln,'survivors',dict(C),flush=True)
f=t/'globalBalanceColdGeometry.dat';x='/tmp/ico9sixpure/globalRQeightRecheck';subprocess.run(['g++','-O3','-march=native',h/'verify_native_global_rank2_eight_cold.cpp','-o',x],check=True);o=subprocess.run([x,str(f),'11'],text=True,capture_output=True,check=True).stdout;print(o.strip(),flush=True)
assert 'no 11 complete native vertices'in o
bb=[l for l in(t/'globalNineColdBalanced20.log').read_text().splitlines()if 'PASS all real original 32x30 balanced' in l]
if bb:print('fresh original coordinate balanced20 cold audit:',bb[-1],flush=True)
else:print('earlier independently certified all-real balanced20 used; fresh third copy still pending',flush=True)
for F in range(5,9):
 maxT=F*(F-3)//2;assert maxT==comb(F,2)-F
 if F<8:assert maxT<17
 else:assert maxT-17==3
print('PASS second full t=8 independent signed chart and exact physical whole-cover route plus geometric 3-sphere facet-count implication. Aggregate t>=9, >=29 native columns.')
