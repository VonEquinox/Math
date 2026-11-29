"""Different target: omit any one of the original 32 facet ROWS. Prove all 30 fixed native vertices remain extreme, and in the hypothetical 5D ten-source opposite projection at most four short circuits can cover >=30 vertices. Combine all-dimension eleven true failure theorem with rank bounds. Does not exclude the (7,7) case."""
from puncture_three_short_cone import h,S,I
from refined_cnf import O
from reflection_search import fs,F,vs
from construct_ico import cross,dot
from itertools import combinations
from pathlib import Path
import tempfile,subprocess
A=[F[f][0]for f in fs];cnt=0
for j,v in enumerate(vs):
 ix=[i for i in range(32)if S[j][i]==O];assert len(ix)==4
 for a,b,c in combinations(ix,3):assert dot(A[a],cross(A[b],A[c]))!=O;cnt+=1
print('PASS all',cnt,'triples of three of the four native active facet normals linearly independent in the golden field. Every one of 30 original vertices stays extreme on deletion of any original facet.',flush=True)
with tempfile.TemporaryDirectory()as td:
 t=Path(td);s=(h/'puncture_short_count_independent.cpp').read_text().replace('n>=31','n>=30').replace('assert(h<=3)','assert(h<=4)').replace('h>=4','h>=5').replace('mx<=30','mx<30').replace('>=31 source','>=30 source').replace('>=4 singletons','>=5 singletons');p=t/'a.cpp';p.write_text(s);e=t/'a';subprocess.run(['g++','-O3','-std=c++17',p,'-o',e],check=True);subprocess.run([e],check=True)
print('PASS row-deletion rank-10 factor pair must be exactly (7,7): any original 5D/ten model for enlarged P must have >=11-5=6 protected failing vertices, each costing a different <=2-slot circuit; at least 30 distinct real extremes among <=10 planar source slots permit <=4. Polar rank <=6 would give a forbidden <=5D exact outer of full Z when the missing physical vertex-row is restored. No claim that rank pair (7,7) is impossible.',flush=True)
