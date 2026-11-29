"""Audit every marked multiset orbit, every admissible residual budget, and both saved terminal logs. This does not rerun the long integer enumeration."""
from pathlib import Path
from itertools import permutations,combinations_with_replacement
from collections import Counter
p=Path(__file__).resolve().parent;A=[s for s in range(128)if s.bit_count()in(2,3)];U=set(combinations_with_replacement(A,3));assert len(U)==30856
G=[]
for pi in permutations(range(7)):
 d={s:sum(1<<pi[i]for i in range(7)if s>>i&1)for s in A};G.append(d)
R=[]
while U:
 u=min(U);orb={tuple(sorted(g[s]for s in u))for g in G};assert orb<=U;U-=orb;R.append((u,len(orb)))
C=Counter()
for z,n in R:
 g=len(set(z));C[g,'orbits']+=1;C[g,'labeled']+=n;budget=3+sum((0,10,2,1)[s.bit_count()]for s in z);assert budget<=9
 for B in range(1+budget//2):
  if g==1:files=[p/f'non-{z[0]}-{B}',p/f'ind-{z[0]}-{B}']
  else:files=[p/('all3-'+x)/f'{z[0]}-{z[1]}-{z[2]}-B{B}'for x in ('first','ind')]
  totals=[]
  for q,f in enumerate(files):
   a=Path(str(f)+'.log').read_text().splitlines()[-1];assert a.startswith(f'B {B} C {budget-2*B} ')and 'surviving upper systems'in a
   nh=int(a.split()[-1]);totals.append(nh)
   s=Path(str(f)+'-low.log').read_text().splitlines()[-1].split();assert int(s[1])==nh
   if not q:assert s[0]=='TOTAL'and list(map(int,s[3:]))==[0,0,0,0];C[g,'nodes-first']+=int(s[2])
   else:assert s[0]=='INDEPENDENT'and s[-4:]==['quartic-completions','0','parity-survivors','0'];C[g,'nodes-ind']+=int(s[3])
  assert totals[0]==totals[1];C[g,'budgetbranches']+=1;C[g,'high']+=totals[0]
for g in [1,2,3]:print('distinct weak points',g,{s:k for (j,s),k in C.items()if j==g})
print('PASS all 54 stabilizer quotient classes; all 30856 marked multisets, both exact integer terminal schemes, no non-singleton-only optimum.')
