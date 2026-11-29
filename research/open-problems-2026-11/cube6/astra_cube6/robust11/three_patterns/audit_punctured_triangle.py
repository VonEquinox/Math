"""Independent marked-type inventory and finite terminal ledger, not a full new execution."""
from pathlib import Path
from itertools import permutations
from collections import Counter
import sys
p=Path(__file__).resolve().parent;flag=sys.argv[1]if len(sys.argv)>1 else'first';assert flag in('first','ind');q=7;V=[s for s in range(128)if s.bit_count()in(1,2,3)];sh=set()
for l in(p.parents[2]/'astra_clifton4'/'real_orbits6.tsv').read_text().splitlines():
 d,*a,m=map(int,l.split());sh.add((d,tuple(sorted(a+[2*d-sum(a)]))))
assert len(sh)==243;rep=[];Sphys=0
for d,a in sorted(sh):
 rows=[s for s in V if sum(a[j]for j in range(7)if (s>>j)&1)==d];loss=60-sum((0,10,2,1)[s.bit_count()]for s in rows)
 if not 0<loss<=14:continue
 allp=set(permutations(a));Sphys+=len(allp);bd=Counter(tuple(sorted(h[:3]))+tuple(sorted(h[3:]))for h in allp)
 for b,num in bd.items():
  assert len(set(x+y for x in permutations(b[:3])for y in permutations(b[3:])))==num;rep.append((loss,d,b))
rep.sort();assert Counter(t[0]for t in rep)=={12:14,14:8}
stats=Counter()
def chk(f,B,C):
 a=Path(str(f)+'.log').read_text().splitlines()[-1];assert a.startswith(f'B {B} C {C} ')and 'surviving upper systems'in a
 nh=int(a.split()[-1]);s=Path(str(f)+'-low.log').read_text().splitlines()[-1].split();assert int(s[1])==nh
 if flag=='first':assert s[0]=='TOTAL'and list(map(int,s[3:]))==[0,0,0,0]
 else:assert s[0]=='INDEPENDENT'and s[-4:]==['quartic-completions','0','parity-survivors','0']
 return nh
for B in range(4):
 f=p/f'{"non"if flag=="first"else"ind"}-7-{B}';stats[3,'raw']+=chk(f,B,6-2*B);stats[3,'cases']+=1
for d in range(4,12):
 L=3+d;cases=[(0,0,None)]+[r for r in rep if r[0]<=L]
 for t,(k,fd,v)in enumerate(cases):
  if d==11 and t==0:
   f=p/'dual_anchor'/('pure4'if flag=='first'else'ind4');stats[d,'raw']+=chk(f,4,6);stats[d,'cases']+=1;continue
  for plus in([0]if L-k<10 else[0,1,8]):
   res=L-k-10*bool(plus)
   for B in range(1+res//2):
    f=p/'hole'/f'{flag}-v7-d{d}-p{plus}-b{B}'if d<=8 else(p/('dual_anchor'if d==11 else'puncture')/f'{flag}-v7-d{d}-t{t}-p{plus}-b{B}');stats[d,'raw']+=chk(f,B,res-2*B);stats[d,'cases']+=1
print('native S3 x S4 nonunit census: 14 of weight 48 plus 8 of weight 46;',Sphys,'labelled nonunit maximal supports.');print('ledger',flag,[(d,stats[d,'cases'],stats[d,'raw'])for d in range(3,12)]);print('PASS each finite branch for puncture at a triple, together with the analytic double-origin pure reduction in PUNCTURED_TRIANGLE_ZH.md.')
