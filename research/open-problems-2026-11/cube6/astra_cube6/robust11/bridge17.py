"""Intersect the genuine fixed-cut/mark/row native census with complete cut-free signed-boundary proofs. Never use capped terminals."""
from itertools import combinations
from pathlib import Path
from collections import Counter,defaultdict
import sys
layers=[(6,0,0),(5,5,0),(5,0,10),(4,8,4),(4,4,12),(3,9,12),(2,10,20)];p=17;q=10;ps=[]
for cut in combinations(range(q+5),5):
 f=tuple(y-x-1 for x,y in zip((-1,)+cut,cut+(q+5,)))+(p,);z=tuple(sum(k*a[d]for k,a in zip(f,layers))-11*t for d,t in enumerate((7,21,35)))
 if sum(max(-k,0)for k in z)<=2:ps.append((f,z))
assert len(ps)==125
keys={};K=list(map(str.split,open('p14-hard-up.in')));files=['p14-hard-free.log','p14-extra-hard.log','p14-b1-free.log','p14-last-hard.log']+[x for x in sys.argv[1:]if x.startswith('free')];done={int(v[1])for f in files for l in open(f)if (v:=l.split())[0]=='KEY' and v[-2:]==['sat','0']}
for v in K:
 z=list(map(int,v));keys[(z[1],z[2],z[3],z[4],*z[-7:-4],z[-3])]=z[0]
qids={}
for l in open('p17global.in'):
 z=list(map(int,l.split()));qids[(z[1],z[2],z[3],z[4],*z[-7:])]=z[0]
qdone={int(v[1])for f in sys.argv[1:]if f.startswith('p17-')for l in open(f)if(v:=l.split())[0]=='QUERY'and v[-2:]==['SAT','0']}
counts=Counter();ct=Counter();live=defaultdict(list)
for l in open('p17-after-budget.keys'):
 n,root,g,h,u,v=map(int,l.split());k,z=ps[h];a,b,c=[z[j]+(u.bit_count()==j+1)+(v.bit_count()==j+1) for j in range(3)]
 if u.bit_count()!=1:u,v=v,u
 assert u.bit_count()==1
 w=(1 if u==v else 2)if v.bit_count()==1 else ((3 if u&v else 6)if v.bit_count()==2 else (7 if u&v else 14));t=(1,w,b,a,*k[:3],k[4]);ii=qids.get((1,w,b,a,*k));reason='left'
 if a:reason='positive-single'
 elif w in (7,14)and b not in(1,2,3,4):reason='mixed-B'
 elif w in (3,6)and b>=6:reason='mixed-B'
 elif w in (1,2)and b>=9:reason='two-single-B'
 elif t in keys and keys[t]in done:reason='free'
 elif ii in qdone:reason='fixed-spectral'
 elif g==2:reason='finished17'
 else:assert ii is not None,(k,z,u,v,t);ct[g,ii]+=1;live[g].append((n,ii,t,keys.get(t,-1)))
 counts[g,reason]+=1
print('rest',[[g,sum(v for(h,i),v in ct.items()if g==h),len([v for(h,i),v in ct.items()if g==h])]for g in range(10)]);print('closed reasons',sorted(counts.items()));print('top shared q',Counter({i:sum(v for(g,j),v in ct.items()if i==j)for g,i in ct}).most_common(40));
for g in [3,4,6,8,9]:print('graph',g,'still signed IDs',sorted(set((ii,key)for n,ii,t,key in live[g])))
