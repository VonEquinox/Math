"""Check raw displayed equations without loading any search code or objective. Seal one positive only on explicit option."""
from pathlib import Path
from collections import Counter
from itertools import combinations
import sys,json,hashlib
p=Path(__file__).resolve().parent
for a in sys.argv[1:]:
 src=Path(a);lines=src.read_text().splitlines();hd=lines[0].split();assert hd[:3]==['TRUE','13','32']
 M=[(v[0],v[1:])for l in lines[1:]if(v:=list(map(int,l.split())))];assert len(M)==32 and all(d>0 and len(c)==7 and sum(c)==2*d for d,c in M)
 y=[sum(sum(c[i]for i in range(6)if s>>i&1)==d for d,c in M)for s in range(64)];assert y[0]==0 and min(y[s]for s in range(1,64)if s!=3)==13
 for pivot in range(7):
  other=[i for i in range(7)if i!=pivot]
  for z in range(7):
   for b in combinations(other,z):
    s=sum(1<<j for j in b);uu=sum(sum(c[j]*(-1 if j in b else 1)for j in range(7))==0 for d,c in M);assert uu==y[min(s,s^127)]
 fn=p.parent/'positive_real_spectrum'/f'{"free"if y[3]else"strict"}-k13-m32.json'
 if not fn.exists():fn.write_text(json.dumps(dict(k=13,m=32,actual_h=y[3],planes=M,hits=y,group=src.name+' native 32 witness'),separators=(',',':')))
 print(src.name,'PASS ordinary six affine coordinates and seven projective charts. h=',y[3],'; rest',dict(sorted(Counter(y[s]for s in range(1,64)if s!=3).items())), 'unique rows',len({(d,tuple(c))for d,c in M}),'sha256',hashlib.sha256(src.read_bytes()).hexdigest())
