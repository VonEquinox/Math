from pathlib import Path
from itertools import combinations
from collections import Counter
import sys
p=Path('/tmp/euler-pair-k13-physical-near');Q=3
rows=[]
def ge(i,a,c):
 if i==6:rows.append(c+[1-a]);return
 for j in range(a+1):ge(i+1,a-j,c+[1-j])
ge(0,5,[]); zs=[[int(sum(c[i]for i in range(6)if s>>i&1)==1)for s in range(64)]for c in rows];decks={tuple(sorted(map(int,l.split())))for l in p.read_text().splitlines()if len(l.split())==32}
hist=Counter(); keys=Counter()
for d in decks:
 v=[sum(zs[i][s]for i in d)for s in range(64)];miss=[(s,v[s])for s in range(1,64)if s!=Q and v[s]<13];assert len(miss)==1
 n=miss[0][0];w=min(n.bit_count(),7-n.bit_count());hist[v[3],w]+=1
 keys[w,min((n^Q).bit_count(),7-(n^Q).bit_count()),v[3]]+=1
print(len(decks),hist,keys)
