"""Reconstruct all S2xS5 nonunit orbits and both independent high/low ledgers for the requested native hole multiplicities."""
from itertools import permutations
from collections import Counter
from pathlib import Path
import sys
p=Path(__file__).resolve().parent;q=3;v=[s for s in range(128)if s.bit_count()in(1,2,3)];W={s:(0,10,2,1)[s.bit_count()]for s in v};ss=set();S=p.parents[2]/'astra_clifton4/real_orbits6.tsv'
for line in S.read_text().splitlines():
 d,*a,msk=map(int,line.split());ss.add((d,tuple(sorted(a+[2*d-sum(a)]))))
assert len(ss)==243;reps=[]
for d,c in sorted(ss):
 m=60-sum(W[s]for s in v if sum(c[j]for j in range(7)if s>>j&1)==d)
 if m==0 or m>21:continue
 g=Counter(tuple(sorted(a[:2])+sorted(a[2:]))for a in set(permutations(c)))
 for a,z in g.items():assert int(len(set(permutations(a[:2])))*len(set(permutations(a[2:]))))==z;reps.append((m,d,a))
reps.sort()
for h in map(int,sys.argv[1:]):
 d=11-h;L=25-2*h;rr=[r for r in reps if r[0]<=L];out=[]
 for mode in('first','ind'):
  n=hi=lo=0
  for ti,(loss,dd,c)in enumerate(rr,1):
   assert 0<=L-loss<10
   for b in range((L-loss)//2+1):
    f=p/'dual_anchor'/f'{mode}-v3-d{d}-t{ti}-p0-b{b}';q1=Path(str(f)+'.log').read_text().splitlines()[-1];q2=Path(str(f)+'-low.log').read_text();z=q2.splitlines()[-1].split();assert q1.startswith(f'B {b} C {L-loss-2*b} ')and 'surviving upper systems'in q1 and int(q1.split()[-1])==int(z[1])and 'SAT 'not in q2
    if mode=='first':assert z[0]=='TOTAL'and list(map(int,z[3:]))==[0,0,0,0];lo+=int(z[2])
    else:assert z[0]=='INDEPENDENT'and z[-4:]==['quartic-completions','0','parity-survivors','0'];lo+=int(z[3])
    n+=1;hi+=int(z[1])
  out.append((n,hi,lo))
 assert out[0][0]==out[1][0];print('actual h',h,'fixed nonunit coefficients orbits',len(rr),'complete branch/high/native-lower counts',out,'PASS: all 27 sheets of any such candidate have original harmonic weight 1.')
