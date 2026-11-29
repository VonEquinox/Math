"""Single elementary integral dual proving a genuine cut face is required in any sixteen real 6-covers of the 6-cube. Accept the native maximal-real catalogue as sole input."""
from itertools import combinations
from collections import Counter
from pathlib import Path
import sys
geo=Path(sys.argv[1]);G=set()
for l in geo.read_text().splitlines():
 d,*s,_=map(int,l.split());c=tuple(sorted(s+[2*d-sum(s)]));G.add((d,c))
assert len(G)==243
C={};D=Counter()
for d,c in G:
 z=[sum(sum(S)==d for S in combinations(c,j))for j in (1,2,3)];cut=(d==1 and c==(0,0,0,0,0,1,1));v=5*z[0]+z[1]+3*z[2];assert v<=60+20*cut
 if not cut and 60-v<=14:D[60-v]+=1;C[d,c]=(z,60-v)
assert 6*(5*7+21+3*35)==966>16*60 and 60+20-5*2-10-3*20==0
print('PASS 243 true maximal types. One cut required, total slack<=14 if unique. Noncut type counts by cost:',sorted(D.items()));print('Four zero-cost extremizers:',[(c,z)for c,(z,v)in C.items()if not v])
