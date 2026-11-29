from pathlib import Path
import json,gzip,subprocess as sp,random
from itertools import combinations,product
from collections import Counter
from rank9_signed_joint_traffic import openpatterns
W=Path.cwd();D=Path('/tmp/euler_nmf_work');O=openpatterns('1657');L=lambda g:sum(1<<i for i in g);S=lambda m:{j for j in range(m.bit_length())if m>>j&1}
def T(A,n):return [L(k for k,m in enumerate(A)if m>>j&1)for j in range(n)]
def whole(R,Q):
 for lines,op in((R,Q),(T(R,Q),len(R))):
  if op!=9 or len(lines)>10:continue
  rr=[S(j)for j in lines];n=len(rr);ss=[set(j for j,r in enumerate(rr)if h in r)for h in range(op)];rd=[len(k)for k in rr];cd=tuple(sorted([len(k)for k in ss],reverse=True))
  for i,H in enumerate(rr):
   if len(H)!=2:continue
   a,b=H;A,B=ss[a],ss[b];I=(A&B)-{i}
   if not I:return False
   X=A-B;Y=B-A;rem=set(range(op))-H;core=set().union(*(rr[k]for k in I))
   if any(rem<=core|rr[k]for k in X|Y):continue
   if n==9:return False
   for k,h in product(X,Y):
    v=tuple(sorted((u+(t in(k,h))for t,u in enumerate(rd)if t!=i),reverse=True))
    if (v,cd)not in O:return False
 return True
def norm(A,n):
 B=T(A,n)
 return all(x&y for j,y in enumerate(A)for x in A[:j])and all(x&y for j,y in enumerate(B)for x in B[:j])and all(2<=v.bit_count()<=7 for v in A+B)and sum(i.bit_count()for i in A)==43
vals=[];src=Counter();all0=json.loads(gzip.decompress((W/'ordered43_unseen_1354_physical.json.gz').read_bytes()))
def emit(A,q,tag):
 if not norm(A,q)or 2 not in [v.bit_count()for v in A+T(A,q)]:return
 vals.append((A,q,whole(A,q)));src[tag]+=1
for tag,o in all0.items():
 for v in o['heldout']:
  emit(T(v,o['p']),9,'actual entirely non-training')
rng=random.Random(431657)
for p in (9,10):
 for _ in range(12000):
  R=[set()for i in range(p)];R[0]={0,1};A=rng.randrange(4,8);B=rng.randrange(max(4,p+1-A),8)if p+1-A<8 else 7;I=A+B-p-1
  if I<0:continue
  peers=list(range(1,p));rng.shuffle(peers);X=peers[I:I+p-B];Y=peers[I+p-B:];assert len(Y)==p-A
  for i in peers[:I]+X:R[i].add(0)
  for i in peers[:I]+Y:R[i].add(1)
  E=[(i,j)for i in range(1,p)for j in range(2,9)];needed=43-sum(map(len,R))
  for i,j in rng.sample(E,needed):R[i].add(j)
  x=[L(w)for w in R];emit(x,9,'random normalized')
  if norm(x,9):emit(T(x,9),p,'random normalized transposed')
# repeated different true row orders are separately checked.
sample=list(vals);rng.shuffle(sample)
for x,q,z in sample[:700]:
 qx=list(x);rng.shuffle(qx);vals.append((qx,q,z));src['independent physical reorder']+=1
cpp=D/'qa_scaffold43_native';sp.run(['g++','-O2','-std=c++17','qa_scaffold43_native.cpp','-o',cpp],check=True)
p=sp.run([cpp],input=''.join(f'{len(r)} {q} '+ ' '.join(map(str,r))+'\n'for r,q,z in vals),text=True,capture_output=True,check=True);w=list(map(int,p.stdout.split()));assert len(w)==len(vals);s=Counter()
for (r,q,z),bits in zip(vals,w):
 assert (not(bits>>len(r)&1))==z,(r,q,z,bits)
 if z:assert not bits,(r,q,z,bits)
 s['possible'if z else'full theorem excludes']+=1;s['detected before full']+=bool(bits&((1<<len(r))-1))
print('PASS: independent row-set full predicate vs native bit-coded prefixes; no viable full geometry rejected at any prefix.',len(w),dict(src),dict(s),flush=True)
