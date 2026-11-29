"""Reconstruct the stabilizer orbit list for each admissible fixed nonunit from 243 maximal real types; check every indexed high and terminal low ledger. Does not rerun searches."""
from itertools import permutations
from pathlib import Path
from collections import Counter
import sys
p=Path(__file__).resolve().parent;flag=sys.argv[1]if len(sys.argv)>1 else'first';lim=int(sys.argv[2])if len(sys.argv)>2 else 5;assert flag in('first','ind')and 3<=lim<=7;q=3;V=[s for s in range(128)if 0<s.bit_count()<=3];sh=set()
for l in (p.parents[2]/'astra_clifton4/real_orbits6.tsv').read_text().splitlines():
 d,*a,bit=map(int,l.split());sh.add((d,tuple(sorted(a+[2*d-sum(a)]))))
assert len(sh)==243;rep=[]
for d,a in sh:
 w=sum((0,10,2,1)[s.bit_count()]for s in V if sum(a[j]for j in range(7)if s>>j&1)==d);loss=60-w
 if 0<loss<=3+2*lim:
  rr=Counter(tuple(sorted(b[:2]))+tuple(sorted(b[2:]))for b in set(permutations(a)))
  for b,m in rr.items():assert len(set(x+y for x in permutations(b[:2])for y in permutations(b[2:])))==m;rep.append((loss,d,b))
rep.sort();stats=Counter()
def chk(d,f,b,c):
 s=Path(str(f)+'.log').read_text().splitlines()[-1];assert s.startswith(f'B {b} C {c} ')and 'surviving upper systems'in s;nh=int(s.split()[-1]);ls=Path(str(f)+'-low.log').read_text().splitlines()[-1].split();assert int(ls[1])==nh
 if flag=='first':assert ls[0]=='TOTAL'and list(map(int,ls[3:]))==[0,0,0,0];steps=int(ls[2])
 else:assert ls[0]=='INDEPENDENT'and ls[-4:]==['quartic-completions','0','parity-survivors','0'];steps=int(ls[3])
 stats[d,0]+=1;stats[d,1]+=nh;stats[d,2]+=steps
for d in range(3,lim+1):
 L=3+2*d
 for ti,(loss,fd,vec)in enumerate([(0,0,None)]+[t for t in rep if t[0]<=L]):
  for plus in ([0]if L-loss<10 else[0,1,4]):
   r=L-loss-10*bool(plus)
   for b in range(r//2+1):
    if d==3:f=p/f'{"non"if flag=="first"else"ind"}-3-{b}'
    elif d==4:f=p/'hole'/f'{flag}-v3-d4-p{plus}-b{b}'
    else:f=p/'puncture'/f'{flag}-v3-d{d}-t{ti}-p{plus}-b{b}'
    chk(d,f,b,r-2*b)
print('maximal shape orbits',len(sh),'admissible nonunit S2xS5 types by loss',dict(Counter(v[0]for v in rep)))
print('deficit,actual branch count,upper configurations,lower nodes',[(d,*(stats[d,i]for i in range(3)))for d in range(3,lim+1)])
print('PASS exact complete ledgers through actual pair-hole deficit',lim,'in method',flag,'; with earlier total deficit >=3 any true 27-family covering all other 62 has hole hits <=',10-lim)
