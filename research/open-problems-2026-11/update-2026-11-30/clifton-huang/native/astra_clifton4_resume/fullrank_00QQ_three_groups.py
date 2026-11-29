"""Structural (necessary, not a cover search) 3-syndrome dark budgets on the full-rank 00QQ branch."""
from collections import Counter
from functools import reduce
from operator import xor
from struct import unpack
from itertools import combinations
import gzip,sys
from pathlib import Path
P,Q,J,C=0x00f,0x03f,0x030,0x82c
patterns=[(P,P,L)for L in (P,J,C,C^Q)]+[(P,C,C^Q)]
count=Counter();hist=Counter();ncen=0
def pick3(G,x,y,w,j):
 for a,d in G[x]:
  for b,e in G[y]:
   if a&b or d+e>1 or (a|b).bit_count()>=j:continue
   for c,f in G[w]:
    if (a|b)&c or d+e+f>1 or (a|b|c).bit_count()>j:continue
    return True
 return False
with gzip.open(sys.argv[1],'rb')as F:
 N,=unpack('<i',F.read(4))
 for i in range(N):
  m,k=unpack('<ii',F.read(8));S=unpack('<'+'H'*k,F.read(k*2));V={0,P,Q,J}
  for s in S:
   if s not in V:V|={x^s for x in V}
  if C not in V or len(V)!=128:continue
  ncen+=m;edges=[r for r in V if r.bit_count()==2];E={0}
  for r in edges:
   if r not in E:E|={u^r for u in E}
  e=len(E).bit_length()-1
  count[e,'all']+=m
  if e<4 or e>6 or P not in E:continue
  raw=[r for r in S if r in E];U={r:k for k,r in enumerate(raw)};allg={P:[],J:[],C:[],C^Q:[]};kmax=5 if e==6 else e-1
  for length in range(1,kmax-1):
   for z in combinations(range(len(raw)),length):
    L=reduce(xor,(raw[j]for j in z),0)
    if L not in allg:continue
    nrare=sum(raw[j].bit_count()==6 for j in z)
    if nrare>1:continue
    allg[L].append((sum(1<<j for j in z),nrare))
  mask=0
  for j,(a,b,c)in enumerate(patterns):
   if pick3(allg,a,b,c,kmax):
    mask|=1<<j;hist[e,j]+=m
  if mask:count[e,'kept']+=m
print('census rank7 containing C',ncen)
for k,v in sorted(count.items()):print(k,v)
print('per-group pattern model feasible necessary',dict(hist))
