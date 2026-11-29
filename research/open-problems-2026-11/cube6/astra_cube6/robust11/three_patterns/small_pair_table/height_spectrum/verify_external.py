"""Independent native validator. Read a POSITIVE result (search log) and store physical 6-coordinates with all 64 hit counts."""
from pathlib import Path
from itertools import combinations_with_replacement as cw
import sys,json,collections
p=Path(__file__).resolve().parent
s=[l.split()for l in Path(sys.argv[1]).read_text().splitlines()if l.startswith('TRUE ')];assert len(s)==1
r=s[0];assert r[2]=='remain';idx=list(map(int,r[3:]));assert len(idx)==32 and all(0<=i<462 for i in idx)
C=sorted((tuple(1-v.count(j) for j in range(7))for v in cw(range(7),5)),reverse=True)
assert len(C)==462 and all(sum(t)==2 for t in C)
planes=[C[i]for i in idx];H=[sum(sum(c[i]for i in range(6)if x>>i&1)==1 for c in planes)for x in range(64)];assert H[0]==0 and H[3]>=6 and min(H[i]for i in range(1,64)if i!=3)>=13
out={'k':13,'m':32,'actual_h':H[3],'planes':[[1,list(c)]for c in planes],'hits':H,'fixed_marked_period_id':int(r[1])};f=p/f'period-extra1-genuine-h{H[3]}.json';f.write_text(json.dumps(out,separators=(',',':')));print('PASS',H[3],collections.Counter(H[i]for i in range(1,64)if i!=3),f)
