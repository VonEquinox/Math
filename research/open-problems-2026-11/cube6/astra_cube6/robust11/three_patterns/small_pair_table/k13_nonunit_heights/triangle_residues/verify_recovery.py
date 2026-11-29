from pathlib import Path
from collections import Counter
from itertools import combinations,permutations
import json,sys
p=Path(__file__).resolve().parent;n=p.parent/'native_layers';C=list(combinations(range(7),3));idx={x:i for i,x in enumerate(C)}
def parse(fn):
 q={};l=fn.read_text().splitlines()
 for u in l:
  o=u.split()
  if o[0]!='leaf':continue
  v=[0]*35
  for w in o[5:]:
   s,k=map(int,w.split(':'));a,b,c=s//100,s//10%10,s%10;v[idx[a,b,c]]=k
  assert sum(v)==int(o[1]);q[tuple(v)]=int(o[3])
 assert l[-1].startswith('SUMMARY 7 k ');return q
base=parse(p/'native1-cap15.log');compact=parse(p/'native1-cap21.log');assert {w:v for w,v in compact.items()if sum(w)<=15}==base
# Exact S7 orbit lookup from actual genuine 13 and 16-cover rows; no code branch/SAT data involved.
rr=[]
def make(s,m):
 if len(s)==6:rr.append(s+(1-m,));return
 for j in range(m+1):make(s+(1-j,),m-j)
make((),5)
for f,tag,k in [(p.parent.parent/'height_spectrum/h3.txt','native13 h3',13),(p.parent.parent/'height_spectrum/h5.txt','native13 h5',13),(n/'native-pairs-positive16.log','native16 h4',16)]:
 if k==13:A=[tuple(map(int,l.split()[1:]))for l in f.read_text().splitlines()[1:]]
 else:A=[rr[int(i)]for i in next(l for l in f.read_text().splitlines()if l.startswith('TRUE')).split('ids ')[1].split()]
 phys=[]
 for q in C:
  t=sum(sum(c[i]for i in q)==1 for c in A)-k;assert t>=0
  t+=sum(sorted([1-a for a in c if a!=1],reverse=True)in([3,1,1],[2,2,1])and all(c[i]<=0 for i in q)for c in A);phys.append(t%3)
 orb={tuple(phys[idx[tuple(sorted(g[i]for i in q))]]for q in C)for g in permutations(range(7))};found=orb & set(compact);assert len(found)==1 and compact[next(iter(found))]==len(orb);print('native hit in exact ternary root catalogue',tag,'residue',sum(phys),'labelled orbit',len(orb))
for nm in ('reverse','joint','degrees','paired','qlut','revzero','rjzero','pricezero','flip','signedY'):
 fn=p/f'{nm}-positive8.log';
 if not fn.exists():continue
 u=fn.read_text().splitlines();assert 'YES'in u[-1].split();l=next(l for l in u if l.startswith('TRUE'));q=int(l.split('marked ')[1].split()[0]);A=[rr[int(i)]for i in l.split('ids ')[1].split()];v=[sum(sum(c[i]for i in range(7)if x>>i&1)==1 for c in A)for x in range(128)];assert len(A)==20 and v[0]==v[127]==0 and v[q]==v[127^q]==5 and all(v[x]>=8 for x in range(1,127)if x not in(q,127^q));assert all(v[1<<i]==8 for i in range(7));print('PASS',nm,'recovered real witness (20 rows / 8, marked',q,'height5), all 128 sign inputs exactly verified',Counter(v[1:64]))
print('agreement of two raw ternary catalogue engines through weight15; 8/13/16 genuine cover controls passed')
