from pathlib import Path
from itertools import product
from collections import Counter
import hashlib,json,subprocess,sys
p=Path(__file__).resolve().parent;subprocess.run([sys.executable,'-B',p/'verify.py',p/'certificates.json'],check=True)
F=lambda k: (29*k+11)//12+int(k%60 in(7,12,19,24,31,36,43,48));data=json.loads((p/'native_blocks.json').read_text());H={}
for z,X in data.items():
 k=int(z);R=[(d,c)for d,c,t in X for i in range(t)];assert len(R)==F(k)and all(type(d)is int and d>0 and len(c)==7 and all(type(a)is int for a in c) and sum(c)==2*d for d,c in R)
 h=[sum(sum(c[j]for j in range(6)if v>>j&1)==d for d,c in R)for v in range(64)];assert h[0]==0 and min(h[v]for v in range(1,64)if v!=3)>=k;H[k]=h[3];print('PASS k',k,'f',F(k),'hole_hits',h[3],'62 native',dict(sorted(Counter(h[v]for v in range(1,64)if v!=3).items())))
assert all(k in H for k in range(15,28));start=next(k for k in range(1,29)if all(j in H for j in range(k,28)));assert start==15
print('PASS free sharp cutoff 15, since k14 > formula; strict sharp cutoff 27, since k26 > formula. Sharpness uses the separately documented exact lower certificates.')
