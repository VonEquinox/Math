import csv,random
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from itertools import permutations,combinations_with_replacement
from subset_weight_rank import exact,determinant
def test(c):
    n=len(c);p=c.count(1);b=sum(a>=2 for a in c);q=sum(a< -p for a in c)
    if not p or not q and not b:return 0
    ordinary=[a for a in c if -p<=a<=1];s=sum(ordinary)
    if s>=0:return 0
    m=len(ordinary); H=[0]
    for x in ordinary+ordinary:H.append(H[-1]+x)
    rec=[i for i in range(m) if H[i]>max(H[i+1:i+m+1])]
    assert rec
    indices=[i for i,a in enumerate(c) if -p<=a<=1];start=indices[rec[0]]
    c=c[start:]+c[:start];ordinary=[a for a in c if -p<=a<=1];indices=[i for i,x in enumerate(c) if -p<=x<=1]
    H=[0]
    for x in ordinary+ordinary:H.append(H[-1]+x)
    rec=[i for i in range(m) if H[i]>max(H[i+1:i+m+1])]
    sel=[]
    for i in rec:
        if not sel or H[i]<H[sel[-1]]-p:sel.append(i)
    assert len(sel)>=F(-s,2*p)-1
    saved=set();bad=0
    for i in sel:
        k=indices[i]; z=0;last=None; ex=[];event=None
        for j in range(n):
            t=(k+j)%n;v=c[t];z+=v
            if v>1 or v< -p:ex.append(t)
            if v>=2:last=(t,k+j>=n,tuple(ex),z)
            if z>0:event=z;break
        if event!=1:bad+=1;continue
        assert last
        t,wr,ex,z=last;assert 1-p<=z<=1 and (t,wr,ex) not in saved;saved.add((t,wr,ex))
    assert bad>=F(-s,2*p)-1-2*b*(b+q+1)
    return len(sel)
D=Path(__file__).parent;cc=0
with (D/'orbits_n6.csv').open() as f:
    for row in csv.DictReader(f):
        gr=[(str(F(int(x),int(row['positive_denominator']))),1) for x in row['sorted_numerators'].split()]
        obj=exact(gr);assert obj['maximal'] and F(obj['weight'])==F(int(row['weight_num']),int(row['weight_den']));cc+=1
r=random.Random(789);cases=marks=0
for _ in range(10000):
    n=r.randrange(5,100);c=r.choices([-200,-80,-30,-10,-5,-1,0,1,1,1,1,2,3,9,100],k=n);m=test(c);marks+=m;cases+=m>0
for n in range(3,9):
    for c in combinations_with_replacement([-2,0,F(1,2),1,3],n):
        h=[tuple(int(mask>>i&1) for i in range(n)) for mask in range(1,2**n) if sum(x for i,x in enumerate(c) if mask>>i&1)==1]
        G=[[sum(v[i]*v[j] for v in h) for i in range(n)] for j in range(n)]
        assert exact([(str(v),m) for v,m in Counter(c).items()])['maximal']==(determinant(G)!=0)
print('PASS public maximal catalogue weights/full ranks',cc,'random negative-drift circle cases',cases,'selected strict records',marks,'and raw rank checks on all five-letter multisets n=3..8')
