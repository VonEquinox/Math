from pathlib import Path
from itertools import permutations
p=Path(__file__).resolve().parent;D={tuple(map(int,l.split()))for l in(p/'h0-native-all.lst').read_text().splitlines()};assert len(D)==71 and all(len(x)==64 for x in D);G=list(a+b for a in permutations(range(2))for b in permutations(range(2,7)))
A=[]
for g in G:A.append([min(s,127^s)for v in range(64)if(s:=sum(1<<g[j]for j in range(6)if v>>j&1))or v==0])
F={}
for d in D:
 k=min(tuple(d[i]for i in y)for y in A);F[k]=F.get(k,0)+1
(p/'h0-native-orbits.lst').write_text(''.join(' '.join(map(str,d))+'\n'for d in F))
print(len(D),'distinct fixed representative residuals;',len(F),'unordered equivalent targets tested; raw orbit mass returned',sum(F.values()))
