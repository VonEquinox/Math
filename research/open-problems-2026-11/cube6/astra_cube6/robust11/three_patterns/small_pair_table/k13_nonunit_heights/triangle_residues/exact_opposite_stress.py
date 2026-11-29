"""Genuine k10/h9 planted row deck with seven 311 and one 221; only B and seven cardinalities passed to the graph solver. Inputs stay unclamped; 27 is not a claimed optimum."""
from pathlib import Path
from itertools import combinations
import sys,subprocess
p=Path(__file__).resolve().parent;pt=list(combinations(range(7),3));eq=list(combinations(range(7),2));h=[tuple(-2 if (i-a)%7==0 else 0 if (i-a)%7 in(1,2)else 1 for i in range(7))for a in range(7)]+[(0,-1,-1,1,1,1,1)];Z={t:0 for t in pt}
for row in h[:7]:Z[tuple(i for i in range(7)if row[i]<=0)]+=1
Z[(0,1,2)]-=2
h.extend(tuple(int(i in e)for i in range(7))for e in eq if e not in((3,4),(5,6)))
def score(rows,s):return sum(sum(r[i]for i in range(7)if s>>i&1)==1 for r in rows)
q0=(1<<4)|(1<<5);assert len(h)==27 and all(score(h,s)==0 if s in (0,127)else score(h,s)==9 if s in(q0,127^q0)else score(h,s)==10 if min(s.bit_count(),(127^s).bit_count())==1 else score(h,s)>=10 for s in range(128))
B=[score(h,sum(1<<i for i in t))-10+Z[t]for t in pt]
f=p/'native7d1e.jobs';f.write_text('stress7d1e 10 9 0 0 0 7 1 0 19\n');data=p/'native7d1e.signed';data.write_text('potential '+' '.join(map(str,B))+'\nSUMMARY 10 '+str(sum(B))+' 1 certified representations through 7 integralB 1\n')
raw=subprocess.check_output([sys.argv[1],f,data,'-1','1'],text=True);dest=p/('native7d1e-'+Path(sys.argv[1]).name+'.log');dest.write_text(raw);L=raw.splitlines();assert ' verdict YES 'in L[-1];rows=[]
def gen(a,m):
 if len(a)==6:rows.append(a+(1-m,));return
 for j in range(m+1):gen(a+(1-j,),m-j)
gen((),5)
seen=0
for v in L:
 if not v.startswith('TRUE '):continue
 q=int(v.split(' marked ')[1].split()[0]);H=[rows[int(j)]for j in v.split('ids ')[1].split()];assert len(H)==27
 assert all(score(H,s)==0 if s in(0,127)else score(H,s)==9 if s in(q,127^q)else score(H,s)==10 if min(s.bit_count(),(127^s).bit_count())==1 else score(H,s)>=10 for s in range(128));seen+=1
assert seen;print('PASS k10/h9, seven actual 311 and one 221, physically valid deck recovered with only B, counts from scratch:',seen,L[-1])
