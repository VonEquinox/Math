"""Complete, checked literal relabellings of 11 source slots, preserving EVERY positive circuit, ranks of all subsets and the UNORDERED two-sided normal signs of every true triple. A and A' are the only duplicate projective pair. A negative result for the common necessary native problem transports; no assertion that the unknown ambient lift is equivariant."""
from ten_eight_native_reduced import *
from itertools import permutations,product
from functools import reduce
import operator as op
def indices(m):return [i for i in range(11)if m>>i&1]
def normal(X):
 s=X[0];m,*z=s;line=z[0].split();n=int(line[1]);C=list(map(int,line[2:2+n]));assert len(C)==n and sum(v.bit_count()==3 for v in C)==11;assert m==(1<<11)-1;SG=list(map(int,z[-1].split()));table=list(map(int,z[-2].split()));V=table[:11];rk=table[11:];assert len(rk)==1024 and rk[0]==0
 H=[]
 for c,t in zip(C,SG):
  if c.bit_count()==3:
   grp=sum(1<<k for k in set(V[j]for j in indices(c)));r=rk[grp];pl=sum(1<<j for j,p in enumerate(V)if rk[grp|1<<p]==r);neg=2047^t^pl;assert t and neg and not t&pl;H.append((c,t,neg))
  else:H.append((c,0,0))
 co=[0,0]+[1]*9
 for ite in range(11):
  rows=[]
  for i in range(11):
   S=[];mask=1<<i
   for c,b,a in H:
    U=tuple(sorted(co[j]for j in indices(c)));p=tuple(sorted(co[j]for j in indices(b)));q=tuple(sorted(co[j]for j in indices(a)))
    if c&mask:tt=(0,min(p,q),max(p,q))
    elif b&mask:tt=(1,p,q)
    elif a&mask:tt=(1,q,p)
    else:tt=(2,min(p,q),max(p,q))
    S.append((len(U),U,tt))
   rows.append((co[i],tuple(sorted(S))))
  clas={t:k for k,t in enumerate(sorted(set(rows)))};new=list(map(clas.get,rows))
  if new==co:break
  co=new
 groups=[[i for i in range(11)if co[i]==t]for t in sorted(set(co))];assert set(groups[0])=={0,1};best=None;P0=None
 for pp in product(*[permutations(g)if len(g)>1 and ix else[g]for ix,g in enumerate(groups)]):
  seq=sum((list(z)for z in pp),[]);perm=[seq.index(i)for i in range(11)];mm=lambda m:sum(1<<perm[j]for j in indices(m));sc=tuple(sorted((mm(c),*sorted((mm(a),mm(b))))for c,a,b in H))
  if best is None or sc<best:best=sc;P0=perm
 # physical rank table literally in the returned canonical labels; checks no rank info silently disappears in dedup.
 tr=tuple(rk[sum(1<<g for g in {V[j]for j,p in enumerate(P0)if m>>p&1})]for m in range(2048))
 return (best,tr),P0
def main():
 groups={};all0={}
 for de in (2,3,4):
  X=json.load(gzip.open(P/f'deg3_e{de}_native.gz','rt'))
  for i,z in X.items():
   k,pp=normal(z);groups.setdefault(k,[]).append((de,int(i),pp))
 sets=list(groups.values());(P/'degree3_isomorphic.json').write_text(json.dumps(sets,separators=(',',':')));print('PASS all mandatory positive labeled cells/ranks/signed-normal physical tasks with actual bijections total',sum(map(len,sets)),'distinct',len(sets),'class sizes',dict(Counter(map(len,sets))),'ordered geometry',dict(Counter(x[0][0]for x in sets)),flush=True)
if __name__=='__main__':main()
