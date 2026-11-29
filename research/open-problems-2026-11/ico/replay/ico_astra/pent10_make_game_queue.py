"""Small-memory master queue for all still-unexcluded TRUE six-failure orbits. Treat only exact integer quotas, or the proven exactly-one stress impossibility, as completions; a game MISS never closes anything."""
from pathlib import Path
from itertools import combinations
from fractions import Fraction as F
import sys,json
h=Path(__file__).resolve().parent;sys.path.insert(0,str(h.parent/'ico_mining'));from reflection_search import G
O=h/'pent10_fivefour';D=O/'mass';gg=[g[32:]for g in G if g[0]==0];W={4,5,10,12,13,15,18,21,22,25};L=[tuple(map(int,l.split()))for l in(D/'n6.dat').open()];mp=lambda a:sum(1<<i for i in a);ix={mp(g[t]for t in d):i for i,d in enumerate(L)for g in gg};assert len(ix)==177100 and len(L)==17875;A={i for i,d in enumerate(L)if len(set(d)&W)==1};assert len(A)==3003
for dn in ('gamma_cover','gamma_pentline','gamma_pentsup','gamma_protected6','gamma_game','numeric'):
 for f in (O/dn).glob('*.json'):
  if f.stem.startswith(('joint_','binary_')):continue
  try:x=json.loads(f.read_text());q=F(x['q'])
  except (json.JSONDecodeError,KeyError):continue
  if q>10:A.update(ix[mp(z)]for z in combinations(tuple(map(int,f.stem.split('_'))),6))
for f in D.glob('result_n6_*of*.log'):
 for l in f.open():
  t=l.split()
  if t[0]=='COVER':assert int(t[3])>10*int(t[4]);A.add(int(t[1]))
P=[(len(set(L[i])&W),*L[i])for i in range(len(L))if i not in A];f=D/(sys.argv[1]if len(sys.argv)>1 else'game_remaining.dat');f.write_text(''.join(' '.join(map(str,z))+'\n'for z in reversed(P)));print('PASS low-memory exact true-six orbit accounting: total',len(L),'certified',len(A),'remaining',len(P),'remaining by stress intersection',dict(sorted(__import__('collections').Counter(z[0]for z in P).items())),flush=True)
