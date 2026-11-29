from pathlib import Path
import sys
W=[tuple(map(int,x.split()[:2]))for x in Path(sys.argv[1]).read_text().splitlines()]
assert len(W)==709 and sum(y for x,y in W)==40770
for m in (1,4):
 for s in (2,3):
  T=set();n=0
  for k in range(4):
   p=Path(f'last_c28_m{m}_s{s}_p{k}.log');L=p.read_text().splitlines();h=0
   for l in L[:-1]:
    v=l.split()
    i,j,x,t=map(int,v[:4]);assert i not in T and W[i]==(j,x) and t==0
    T.add(i);h+=x
   assert L[-1]==f'TOTAL L={h} live=0';n+=h
  assert T==set(range(len(W))) and n==40770
  print(f'model {m}, {s} exterior: {len(W)} verified physical reps, {n} labelled, zero.')
