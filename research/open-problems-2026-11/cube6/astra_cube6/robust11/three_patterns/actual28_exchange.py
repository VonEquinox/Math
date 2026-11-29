"""Generate a compact reproducible witness for every distinct achieved puncture multiplicity. No negative assertion from a bounded search."""
from pathlib import Path
from itertools import combinations_with_replacement, combinations
from collections import deque
import json,random,sys
from verify_actual28 import check
p=Path(__file__).resolve().parent;o=p/'actual28';rng=random.Random(1131)
rows=[tuple(1-z.count(i)for i in range(7))for z in combinations_with_replacement(range(7),5)]
idx={r:i for i,r in enumerate(rows)}
def mask(c):return sum(1<<s for s in range(64)if sum(c[i]for i in range(6)if s>>i&1)==1)
M=list(map(mask,rows));qmask=1<<3;V=[i for i in range(1,64)if i!=3]
G=[json.loads(x.read_text())['rows']for x in o.glob('cover28-h*.json')];G.append([c for D,c in json.loads((p/'pair-zero-28-native.json').read_text())['rows']if D==1]);G=deque(tuple(sorted(idx[tuple(c)] for c in s))for s in G);wanted=set(range(0,29));allhs=set();seen=set(G)
for S in list(G):
 y=check([rows[j]for j in S]);wanted.discard(y[3])
def save(S):
 R=[rows[v]for v in S];y=check(R);h=y[3];assert y[0]==0 and all(y[i]>=11 for i in V);z=o/f'cover28-h{h}.json'
 if not z.exists():z.write_text(json.dumps(dict(actual_h=h,rows=R,q=3,hits=y,method='at most two original unit substitutions'),separators=(',',':')));print('NEW h',h,flush=True)
 return h
for S in list(G):save(S)
it=0
while G and it<(int(sys.argv[1])if len(sys.argv)>1 else 400):
 S=G.popleft();it+=1;y=check([rows[j]for j in S]);h=y[3];print('seed',it,h,'queue',len(G),flush=True);decor=0;ij=list(combinations(range(28),2));rng.shuffle(ij)
 for i,j in ij:
  u,v=M[S[i]],M[S[j]];forced=wat=0
  for a in V:
   n=11-y[a]+((u>>a)&1)+((v>>a)&1)
   if n>0:wat|=1<<a
   if n==2:forced|=1<<a
  choices=[t for t,m in enumerate(M)if forced&~m==0];rng.shuffle(choices)
  for t in choices:
   missing=wat&~M[t]
   for t2 in choices:
    if t2<t or missing&~M[t2]:continue
    h0=h-((u>>3)&1)-((v>>3)&1)+((M[t]>>3)&1)+((M[t2]>>3)&1)
    if h0 not in wanted and (decor>=4 or rng.random()>.003):continue
    s=tuple(sorted([id for k,id in enumerate(S)if k not in (i,j)]+[t,t2]))
    if s in seen:continue
    seen.add(s);G.append(s)
    if h0 in wanted:assert save(s)==h0;wanted.remove(h0)
    else:decor+=1
