"""Exact finite-field rank pruning across all actual support-role branches.
Use a prime greater than every possible nonzero true A minor by Hadamard."""
from pathlib import Path
q=Path(__file__).resolve().parent/'t10_generic_two_dense_one_intersection_physical.py'
s=q.read_text()
exec(s[:s.index('with tempfile.TemporaryDirectory')])
assert opt.circuits in (23,24,25)
Z1=Z0[:-sum(len(U)for U in I)]
# The preceding loop already serialised the ordinary support R. Interleave
# with obligatory support L; impose L on external targets only at zero spare.
Z0=Z1
for U in I:
 w,n,d,n0,ne,m=U[:6]
 Y=U[6+m:];G0=Y[:30];G1=Y[30:60];D0=Y[60:]
 assert len(D0)==n0
 L=list(D0[:ne])+[0]*(n0-ne)
 if not d:
  for k,g in enumerate(G0):
   if g.bit_count()!=1:continue
   p=next(bits(g));assert p>=ne
   allow=0
   for j in bits(G1[k]):allow|=D0[j]
   L[p]=D0[p]&~allow
 Z0.extend([*U,*L])
F=R/f't10_generic_two_dense_one_intersection_physical{Ptag}_candidates.dat'
D=[tuple(map(int,l.split()))for l in F.open()if l.strip()]
print('input exact coupled physical candidates',len(D),flush=True)
assert all(len(d)==10 and d[3]<=7 for d in D)
D=list(reversed(D))
Z0.extend([len(D),*(x for q in D for x in q)])
with tempfile.TemporaryDirectory(prefix='ico_transverse_m3_deep_')as td:
 exe=Path(td)/'proof'
 subprocess.run(['g++','-std=c++17','-O3','-march=native',R/'t10_generic_two_dense_one_intersection_exact_rows_cold.cpp','-o',exe],check=True)
 with(R/f't10_generic_two_dense_one_intersection_exact_rows_cold{Ptag}_candidates.dat').open('w')as f:
  subprocess.run([exe,'--deep'],input=' '.join(map(str,Z0))+'\n',text=True,stdout=f,check=True)
