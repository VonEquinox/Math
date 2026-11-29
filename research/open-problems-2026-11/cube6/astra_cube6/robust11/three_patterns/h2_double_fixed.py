"""F is a forced crossing cut. Exactly one other through-plane G, and every remaining 25 sheet is double-unit. All original nonunit G are ruled separately by h2-throughN-final.log."""
from pathlib import Path
from itertools import combinations_with_replacement
from collections import defaultdict
import subprocess
p=Path(__file__).resolve().parent;o=p/'h2double';o.mkdir(exist_ok=True);F=(1,0,1,0,0,0,0);Y={int(l.split()[0]):tuple(map(int,l.split()[3:]))for l in(p/'pair-mitm-bil.in').read_text().splitlines()[1:63]};ga=(p/'fixed-cut-one.in').read_text().splitlines()[:73];assert len(ga)==73
def add(u,v):return (u[0]^v[0],sum(((((u[1]>>(4*i))&15)+((v[1]>>(4*i))&15))%5)<<(4*i)for i in range(6)),(u[2]+v[2])%12,u[3]+v[3],u[4]+v[4])
def neg(u):return (u[0],sum((-((u[1]>>(4*i))&15)%5)<<(4*i)for i in range(6)),(-u[2])%12,-u[3],-u[4])
def hit(c,s):return int(sum(c[i]for i in range(6)if s>>i&1)==1)
def lev(s):
 a=(s&3).bit_count();b=(s&~3).bit_count()
 if a==2:a=0;b=5-b
 elif a==1:b=min(b,5-b)
 return b-1 if not a else b+4
S=defaultdict(list)
for z in combinations_with_replacement(range(7),5):
 c=tuple(1-z.count(j)for j in range(7))
 if c!=F and hit(c,3):S[tuple(sorted(c[:2])+sorted(c[2:]))].append(c)
assert sum(map(len,S.values()))==139 and len(S)==5
for i,(K,L)in enumerate(sorted(S.items())):
 pref=o/f'f{i}';quan=[0]*7
 for v in Y:quan[lev(v)]+=hit(F,v)+hit(K,v)
 ff=Path(str(pref)+'-orbits.txt');z=subprocess.check_output([str(p/'crosscut_fixed_census'),str(ff),'25',*map(str,quan)],text=True);ls=[l.split()for l in ff.read_text().splitlines()if l.startswith('N')];E=sorted(set(tuple(map(int,l[11:]))for l in ls));im=max([int(l[1])for l in ls]or[0]);jm=max([int(l[2])+int(l[7])for l in ls]or[0]);assert im<=3 and jm<=6 and len(E)<=53
 with Path(str(pref)+'-mitm.in').open('w')as f,Path(str(pref)+'-normal.in').open('w')as g:
  f.write('\n'.join(ga)+'\n');print(len(L),quan[3]-quan[0],quan[2]-quan[1],file=f);print(len(L),25,file=g)
  for c in L:
   sg=(0,0,0,0,0)
   for s in Y:
    if hit(c,s):sg=add(sg,Y[s])
   print(*neg(sg),file=f);print(*(11-hit(F,s)-hit(c,s)if s in Y else 0 for s in range(64)),file=g)
  print(len(E),file=f)
  for e in E:print(*e,file=f)
 Path(str(pref)+'-specials.txt').write_text('\n'.join(map(str,L))+'\n');print('class',i,K,'labelled rows',len(L),'profiles',len(E),'macro systems',len(ls),'caps',im,jm,flush=True)
