from pathlib import Path
from itertools import combinations
D=Path(__file__).parent;O=D/'n8_two_inputs';O.mkdir(exist_ok=True);N=226;ps=list(combinations(range(8),2))
with(D/'eight_two_bad_codes.txt').open()as f:
 for m in range(int(f.readline())):
  f.readline()
  lam=list(map(int,f.readline().split()));H=[list(map(int,f.readline().split()))[1:]for _ in lam]
  eq=[]
  for r,(l,h)in enumerate(zip(lam,H)):
   Z={}
   for y in h:
    z=0
    for j,(a,b)in enumerate(ps):
     if (y>>a)&(y>>b)&1:z|=l<<(8*j)
    den=1 if r<11 else 0
    if r>=11:z|=1<<(224+r-11)
    z|=(((den-(l&y).bit_count())//2)&1)<<N
    while y:
     t=(y&-y).bit_length()-1
     if t in Z:y^=Z[t][0];z^=Z[t][1]
     else:Z[t]=(y,z);break
    if not y:eq.append(z)
  B={}
  for z in eq:
   while z:
    t=(z&-z).bit_length()-1
    if t in B:z^=B[t]
    else:B[t]=z;break
  assert N not in B
  with(O/f'{m:03}.txt').open('w')as o:
   print(*lam,file=o)
   for h in H:print(len(h),*h,file=o)
   print(len(B),file=o)
   for z in B.values():print(*[(z>>(64*j))%2**64 for j in range(4)],file=o)
  print(m,len(B),flush=True)
