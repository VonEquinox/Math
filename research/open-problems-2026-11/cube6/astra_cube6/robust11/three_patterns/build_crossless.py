"""Generate separate proof tooling for h>=1 active, non-cut through planes. No modification to the certified h=0 sources."""
from pathlib import Path
from itertools import combinations,permutations
p=Path(__file__).resolve().parent
s=(p/'pair_pure_upper.cpp').read_text().replace('census.size()==53','census.size()==32').replace('T=27','T=26').replace('normal[q]+=11*pointW[s][q]','normal[q]+=(11-(int(bool(s&1))-int(bool(s&4))+int(bool(s&32))==1))*pointW[s][q]')
(p/'h1_pure_upper.cpp').write_text(s)
s=(p/'pair_pure_mitm.cpp').read_text()
for a,b in [('int bin[10][10],sz[10],mult[10]','int nh,bin[11][10],sz[11],mult[11]'),('S marks[10][10]','S marks[11][10]'),('uint32_t picks[10]','uint32_t picks[11]'),('i<10;i++){D d=decode(sz[i]','i<11;i++){D d=decode(sz[i]'),('j<10;j++){picks[j]','j<11;j++){picks[j]'),('read(f,target);o.open','read(f,target);f>>nh;assert(nh>=1&&nh<=5);mult[10]=nh;o.open'),('j<10;j++){f>>sz[j]','j<11;j++){f>>sz[j]'),('e[1]==e[2]','e[1]==e[2]+nh')]:
 assert a in s,a;s=s.replace(a,b)
(p/'crossless_shadow_mitm.cpp').write_text(s)
src=(p/'pair_pure_prepare.py').read_text()
exec(src[:src.index(';E=')]);exec(src[src.index('def add('):src.index("with(p/'pair-pure-mitm.in'")])
D=[]; zero=(0,0,0,0,0)
for b0,b1 in combinations(B,2):
 T=[j for j in B if j not in(b0,b1)];sg=set()
 for i in(0,1):
  for z in T:
   c=[0]*7;c[i]=1
   for u in T:c[u]=1 if u!=z else -1
   sig=zero
   for mask,y in Y.items():
    if sum(c[j] for j in range(6) if mask>>j&1)==1:sig=add(sig,y)
   sg.add(sig)
 assert len(sg)==1
 D.append(neg(sg.pop()))
assert len(set(D))==10
for h in range(1,6):
 E=sorted(set(tuple(map(int,l.split()[11:]))for l in(p/f'crossless-h{h}-orbits.txt').read_text().splitlines()if l.startswith('N')))
 with(p/f'crossless-h{h}-shadow.in').open('w')as f:
  print(*t,h,file=f)
  for g in G:
   print(len(g),file=f)
   for j in g:print(j,*Y[j],file=f)
  print(10,file=f)
  for j,sg in enumerate(D):print(64+j,*sg,file=f)
  print(len(E),file=f)
  for e in E:print(*e,file=f)
 print('h',h,'profiles',len(E),'max high count',max(int(l.split()[1]) for l in (p/f'crossless-h{h}-orbits.txt').read_text().splitlines() if l.startswith('N')),flush=True)
